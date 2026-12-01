use std::{
    cmp::Reverse,
    sync::{Arc, OnceLock},
};

use crate::{
    align::{Alignment, IndelShifter},
    aligner::{Aligner, AlignerBuilder},
    reads::{
        builder::{build_record, build_unmapped_record},
        compound::{
            EdgeType, Seed, SeedCollection, TagValue, Weighted, compute_chain_bounds,
            compute_extensions, prune_isolated_seeds, seed_to_record,
        },
        extended::ExtendedSeed,
        segments::{
            BandedSegmentScheme, BitsChainer, SegmentChain, SegmentConfig, alignment_bits,
            extract_chains, partition_by_diagonal,
        },
    },
    seeding::SeedCollector,
    writer::{AlignmentWriter, OutputFormat, RecordWriter},
};
use noodles::sam::alignment::{
    RecordBuf,
    record::{
        Flags,
        cigar::{Op, op::Kind},
        data::field::Tag,
    },
    record_buf::{Cigar, Data, data::field::Value},
};
use ordered_float::OrderedFloat;
use parallax::{
    config::{self, FilteringConfig, SeedingConfig},
    index::Index,
    reference::InMemoryReference,
    utils::{
        sequence::{complement, reverse_complement_into},
        telemetry::{RecorderExt, summary::SimpleSummaryRecorder},
    },
};

static SEED_WRITER: OnceLock<Arc<AlignmentWriter>> = OnceLock::new();
static CHAIN_WRITER: OnceLock<Arc<AlignmentWriter>> = OnceLock::new();
static BOUNDS_WRITER: OnceLock<Arc<AlignmentWriter>> = OnceLock::new();

pub struct ExplanatoryAlignerBuilder<'a> {
    reference: &'a InMemoryReference,
    index: &'a dyn Index,
    writer: &'a dyn RecordWriter,
    no_secondary: bool,
}

impl<'a> ExplanatoryAlignerBuilder<'a> {
    pub fn no_secondary(mut self, no_secondary: bool) -> Self {
        self.no_secondary = no_secondary;
        self
    }
}

impl<'a> AlignerBuilder<'a> for ExplanatoryAlignerBuilder<'a> {
    type AlignerType = ExplanatoryAligner<'a>;

    fn new(
        reference: &'a InMemoryReference,
        index: &'a dyn Index,
        writer: &'a dyn RecordWriter,
    ) -> Self {
        Self {
            reference,
            index,
            writer,
            no_secondary: false,
        }
    }

    fn build(self) -> Self::AlignerType {
        let cfg = config::get();

        let make_writer = |path: &str,
                           cell: &'static OnceLock<Arc<AlignmentWriter>>|
         -> Option<Arc<AlignmentWriter>> {
            if path.is_empty() {
                return None;
            }
            let path = path.to_string();
            let reference = self.reference;
            Some(Arc::clone(cell.get_or_init(|| {
                let format = OutputFormat::from_path(std::path::Path::new(&path))
                    .unwrap_or(OutputFormat::Sam);
                let file = std::fs::File::create(&path)
                    .unwrap_or_else(|e| panic!("failed to create {path}: {e}"));
                let repo = noodles::fasta::Repository::default();
                Arc::new(
                    AlignmentWriter::builder(Box::new(file), format, repo)
                        .add_contigs(
                            reference
                                .all_chrom_info()
                                .iter()
                                .map(|c| (c.name.as_str(), c.length as u64)),
                        )
                        .build()
                        .unwrap_or_else(|e| panic!("failed to write header to {path}: {e}")),
                )
            })))
        };

        ExplanatoryAligner {
            reference: self.reference,
            index: self.index,
            writer: self.writer,
            seed_writer: make_writer(&cfg.seeding.debug_seeds_sam, &SEED_WRITER),
            chain_writer: make_writer(&cfg.seeding.debug_chains_sam, &CHAIN_WRITER),
            bounds_writer: make_writer(&cfg.seeding.debug_bounds_sam, &BOUNDS_WRITER),
            seeder: SeedCollector::new(),
            aligner: crate::align::DpAligner::from_config(&cfg.alignment, &cfg.block_aligner),
            _all_seeds: Vec::new(),
            no_secondary: self.no_secondary,
            seeding_cfg: cfg.seeding.clone(),
            _filtering_cfg: cfg.filtering.clone(),
            normalize_indels: cfg.alignment.normalize_indels,
            indel_shifter: IndelShifter::new(),
        }
    }
}

pub struct ExplanatoryAligner<'a> {
    reference: &'a InMemoryReference,
    index: &'a dyn Index,
    writer: &'a dyn RecordWriter,
    seed_writer: Option<Arc<AlignmentWriter>>,
    chain_writer: Option<Arc<AlignmentWriter>>,
    bounds_writer: Option<Arc<AlignmentWriter>>,
    seeder: SeedCollector,
    aligner: crate::align::DpAligner,
    _all_seeds: Vec<ExtendedSeed>,
    no_secondary: bool,
    seeding_cfg: SeedingConfig,
    _filtering_cfg: FilteringConfig,
    normalize_indels: bool,
    indel_shifter: IndelShifter,
}

impl<'a> Aligner<'a> for ExplanatoryAligner<'a> {
    fn align(&mut self, name: &str, query: &[u8], quality: &[u8]) -> std::io::Result<()> {
        log::debug!("aligning {} ({}bp)", name, query.len());
        let start = std::time::Instant::now();

        let k = self.index.k();

        let query_len = query.len();
        let mut query_rc = Vec::with_capacity(query_len);
        reverse_complement_into(query, &mut query_rc);

        let mut all_seeds: Vec<crate::reads::compound::AtomicSeed> = Vec::new();
        self.seeder.gather_seeds_both_strands(
            query,
            &query_rc,
            self.index,
            name,
            &self.seeding_cfg,
            &mut all_seeds,
        );
        all_seeds.sort_unstable_by_key(|s| (s.read_start(), s.chrom_id(), s.is_reverse()));

        log::debug!("read {}: {} seeds", name, all_seeds.len());

        let collection = SeedCollection::new(k, all_seeds);
        let compounds = collection.compound_seeds();

        let mut compounds: Vec<_> = compounds
            .into_iter()
            .map(|s| {
                let (l, r) = compute_extensions(&s, k, query, &query_rc, self.reference, 500);
                s.set_extensions(l, r)
            })
            .collect();

        let full_count = compounds.len();
        prune_isolated_seeds(&mut compounds, k, 400, 800, 100);
        compounds.sort_unstable_by_key(|s| s.read_start());
        let pruned_count = compounds.len();
        log::debug!("pruned seeds from {} to {}", full_count, pruned_count);

        if let Some(ref seed_writer) = self.seed_writer {
            log::debug!("dumping {} seeds to SAM/BAM", compounds.len());
            for (i, seed) in compounds.iter().enumerate() {
                // SEQ is always taken from the forward-strand query at the seed's
                // forward-strand coordinates. For FLAG=16 records IGV RC's the SEQ
                // to compare against the reference, and RC(query_rc[b..e]) =
                // query[read_start..read_end], so this is the correct orientation.
                let b = seed.read_start() as usize;
                let e = seed.read_end(k) as usize;
                let (fwd_ext, rev_ext) = seed.extension();
                let tags = vec![
                    (String::from("XN"), TagValue::Int(i as i64)),
                    (
                        String::from("XF"),
                        TagValue::Int(seed.multiplicity() as i64),
                    ),
                    (String::from("XW"), TagValue::Flt(seed.weight())),
                    (String::from("XU"), TagValue::Int(fwd_ext as i64)),
                    (String::from("XV"), TagValue::Int(rev_ext as i64)),
                ];
                let record =
                    seed_to_record(name, k, query_len, seed, &query[b..e], &quality[b..e], tags);
                seed_writer
                    .write_record(&record)
                    .expect("seed write failed");
            }
            seed_writer.finish().expect("finish failed");
        }

        // Diagonal bands.
        let mut bands = partition_by_diagonal(&compounds, k, 800, query_len);
        let total_bands = bands.len();
        bands.retain(|b| b.coverage >= 0.33);
        bands.sort_by_key(|b| Reverse(OrderedFloat(b.coverage)));

        log::debug!("Bands recovered: {}, keeping {}", total_bands, bands.len());
        log::debug!("band\tchrom\tdiag\tstrand\tcount\tspan\tcoverage\tdiag_var");
        for (i, band) in bands.iter().enumerate() {
            log::debug!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.1}",
                i,
                &self.reference.chrom_name(band.chrom_id as usize),
                band.central_diagonal.floor() as i64 + 1,
                if band.is_reverse { "-" } else { "+" },
                band.members.len(),
                band.ref_max.max(band.ref_min) - band.ref_min.min(band.ref_max),
                band.coverage,
                band.diagonal_variance,
            );
        }

        // Records are written once the read is finished, so they can carry its
        // alignment time.
        let mut records: Vec<RecordBuf> = Vec::new();

        // The bits-scored DP explains the read in a single pass over all seeds;
        // the banded scheme makes one pass per diagonal band.
        let chaining = &config::get().chaining;
        let passes = if chaining.bits_scoring { 1 } else { bands.len() };
        // Kept after chaining to score each record's alternatives for its MAPQ.
        let mut bits_chainer = chaining.bits_scoring.then(|| BitsChainer::new(&compounds, k));
        let max_direct_occurrences = if self.seeding_cfg.mid_seed_occurrences > 0 {
            self.seeding_cfg.mid_seed_occurrences
        } else {
            self.seeding_cfg.max_seed_occurrences
        };
        for band_rank in 0..passes {
            let mut band_chains: Vec<SegmentChain> = if let Some(chainer) = bits_chainer.as_mut() {
                chainer
                    .chain(chaining, |qs, qe, rs, re, chrom_id, is_reverse| {
                        self.gap_bits(qs, qe, rs, re, chrom_id, is_reverse, query)
                    })
                    .into_iter()
                    .collect()
            } else {
                let band = &bands[band_rank];
                let band_scheme = BandedSegmentScheme::new(
                    SegmentConfig {
                        read_gap_cost_per_base: 0.010,
                        diag_dev_cost_per_base: 0.004,
                        max_read_gap: 600,
                        ..SegmentConfig::default_for_k(k)
                    },
                    band.chrom_id,
                    band.is_reverse,
                    band.central_diagonal,
                    band.diagonal_variance,
                    15.0, // sv_break_penalty
                    4.0,
                    600,
                );
                extract_chains(&compounds, k, &band_scheme)
            };
            band_chains.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap());

            for (chain_num, chain) in band_chains.iter().enumerate() {
                if let Some(ref chain_writer) = self.chain_writer {
                    let read_len = query_len as u32;
                    let alts: Vec<String> = chain
                        .chain
                        .iter()
                        .map(|&seed_num| {
                            let seed = &compounds[seed_num];
                            let (left_clip, right_clip) = if seed.is_reverse() {
                                (read_len - seed.read_end(k), seed.read_start())
                            } else {
                                (seed.read_start(), read_len - seed.read_end(k))
                            };
                            let left = if left_clip > 0 {
                                format!("{}S", left_clip)
                            } else {
                                String::new()
                            };
                            let right = if right_clip > 0 {
                                format!("{}S", right_clip)
                            } else {
                                String::new()
                            };
                            let chrom = self.reference.chrom_name(seed.chrom_id() as usize);
                            let strand = if seed.is_reverse() { "-" } else { "+" };
                            let mapq = (seed.weight().floor() as i32).min(200);
                            format!(
                                "{},{},{},{}{}={},{},0;",
                                chrom,
                                seed.ref_start() + 1,
                                strand,
                                left,
                                seed.length(k),
                                right,
                                mapq
                            )
                        })
                        .collect();
                    let g = alts.len();
                    for (i, &seed_num) in chain.chain.iter().enumerate() {
                        let seed = &compounds[seed_num];

                        let b = seed.read_start() as usize;
                        let e = seed.read_end(k) as usize;
                        let sa_parts: Vec<String> = (0..g)
                            .filter(|v| *v != i)
                            .map(|v| alts[v].clone())
                            .collect();
                        let tags = vec![
                            (String::from("XG"), TagValue::Int(band_rank as i64)),
                            (String::from("XR"), TagValue::Int(chain_num as i64)),
                            (String::from("XS"), TagValue::Int(i as i64)),
                            (
                                String::from("XK"),
                                TagValue::Int(seed.multiplicity() as i64),
                            ),
                            (String::from("SA"), TagValue::Str(sa_parts.join(""))),
                        ];
                        let record = seed_to_record(
                            name,
                            k,
                            query_len,
                            seed,
                            &query[b..e],
                            &quality[b..e],
                            tags,
                        );
                        chain_writer
                            .write_record(&record)
                            .expect("chain write failed");
                    }
                }

                let n = chain.chain.len();
                let eff = compute_chain_bounds(&compounds, &chain.chain, &chain.edge_type, k);

                if let Some(ref bounds_writer) = self.bounds_writer {
                    for (rank, seed) in eff.iter().enumerate() {
                        let b = seed.read_start() as usize;
                        let e = seed.read_end(k) as usize;
                        let tags = vec![
                            (String::from("XG"), TagValue::Int(band_rank as i64)),
                            (String::from("XR"), TagValue::Int(chain_num as i64)),
                            (String::from("XS"), TagValue::Int(rank as i64)),
                        ];
                        let record = seed_to_record(
                            name,
                            k,
                            query_len,
                            seed,
                            &query[b..e],
                            &quality[b..e],
                            tags,
                        );
                        bounds_writer.write_record(&record).expect("bounds write failed");
                    }
                }

                let mut gap_alignments: Vec<Option<Alignment>> = vec![None; n];
                for rhs_rank in 1..n {
                    let lhs_rank = rhs_rank - 1;
                    if chain.edge_type[lhs_rank] != EdgeType::Continuation {
                        continue;
                    }
                    let lhs = &eff[lhs_rank];
                    let rhs = &eff[rhs_rank];
                    let lhs_read_right = lhs.read_end(k);
                    let rhs_read_left  = rhs.read_start();
                    // ref_start/ref_end are always genomic low/high. The SW call needs rs <= re.
                    // fwd: gap runs from lhs high end to rhs low end.
                    // rev: gap runs from rhs high end to lhs low end (rhs is at lower genomic coords).
                    let (lhs_ref_right, rhs_ref_left) = if lhs.is_reverse() {
                        (rhs.ref_end(k), lhs.ref_start())
                    } else {
                        (lhs.ref_end(k), rhs.ref_start())
                    };
                    let ga = self.align_gap_bounds(
                        lhs_read_right, rhs_read_left,
                        lhs_ref_right, rhs_ref_left,
                        lhs.chrom_id(), lhs.is_reverse(),
                        query,
                    );
                    if let Some(aln) = ga {
                        gap_alignments[lhs_rank] = Some(aln);
                    }
                }

                let mut segments: Vec<AlignedSegment> = vec![];
                let mut segment_start_rank = 0;
                let mut current_segment: Vec<Alignment> = vec![];
                for i in 0..n {
                    let seed = &eff[i];
                    current_segment.push(Alignment::from_perfect_match(seed.length(k)));
                    let has_gap_after = gap_alignments[i].is_some();
                    if has_gap_after {
                        current_segment.push(gap_alignments[i].take().unwrap());
                    } else {
                        let first = &eff[segment_start_rank];
                        let last  = &eff[i];
                        let is_reverse = seed.is_reverse();
                        let combined = Alignment::concat(&current_segment);
                        current_segment.clear();
                        let combined = if is_reverse { combined.reversed() } else { combined };
                        let read_start = first.read_start();
                        let read_end   = last.read_end(k);
                        // ref_start/ref_end are genomic low/high. For the segment we want the
                        // genomic low end as ref_start and high end as ref_end regardless of strand.
                        let ref_start = first.ref_start().min(last.ref_start());
                        let ref_end   = first.ref_end(k).max(last.ref_end(k));
                        let mut segment = AlignedSegment {
                            chrom_id: first.chrom_id(),
                            read_start,
                            read_end,
                            ref_start,
                            ref_end,
                            is_reverse,
                            alignment: combined,
                        };
                        // On the whole segment, so indels can move across the
                        // seed / gap-alignment boundaries that placed them.
                        if self.normalize_indels {
                            segment.normalize_indels(query, self.reference, &mut self.indel_shifter);
                        }
                        segments.push(segment);
                        segment_start_rank = i + 1;
                    }
                }
                assert!(current_segment.is_empty());

                let mut mapqs = vec![0u8; segments.len()];
                if let Some(chainer) = bits_chainer.as_mut() {
                    for (seg, mapq) in segments.iter().zip(mapqs.iter_mut()) {
                        *mapq = chainer.mapq(
                            seg.read_start,
                            seg.read_end,
                            seg.chrom_id,
                            seg.ref_start,
                            seg.ref_end,
                            chaining,
                            max_direct_occurrences,
                            |qs, qe, rs, re, chrom_id, is_reverse| {
                                self.gap_bits(qs, qe, rs, re, chrom_id, is_reverse, query)
                            },
                        );
                    }
                }

                let n = segments.len();
                // Segment 0 is written soft-clipped (not supplementary), the rest hard-clipped.
                let alts: Vec<String> = segments
                    .iter()
                    .zip(&mapqs)
                    .enumerate()
                    .map(|(i, (seg, &mapq))| {
                        seg.sa_tag_value(query_len as u32, mapq, i == 0, self.reference)
                    })
                    .collect();

                for (seg_num, seg) in segments.iter().enumerate() {
                    let seg_alts: Vec<&str> = (0..n)
                        .filter(|&i| i != seg_num)
                        .map(|i| (&alts[i]) as &str)
                        .collect();
                    let seg_alt = seg_alts.join(";");

                    let mut tags: Vec<(String, TagValue)> = vec![];
                    if seg_alt.len() > 0 {
                        tags.push(("SA".to_string(), TagValue::Str(seg_alt)));
                    }

                    if let Err(e) = seg.validate() {
                        log::error!("segment validation failed: {}", e);
                        log::error!("  cigar: {}", seg.cigar_string(query_len as u32, false));
                        continue;
                    }

                    if let Err(e) = seg.validate_sequences(query, self.reference) {
                        let chrom_name = self.reference.chrom_name(seg.chrom_id as usize);
                        let strand = if seg.is_reverse { "-" } else { "+" };
                        log::error!(
                            "sequence validation failed: {} {}:{}-{} {}: {}",
                            name,
                            chrom_name,
                            seg.ref_start,
                            seg.ref_end,
                            strand,
                            e
                        );
                        log::error!("  cigar: {}", seg.cigar_string(query_len as u32, false));
                        log::error!("  read: {}..{}", seg.read_start, seg.read_end);
                        continue;
                    }

                    let rec = seg.to_record(
                        name,
                        query,
                        quality,
                        tags,
                        mapqs[seg_num],
                        seg_num > 0,
                        chain_num > 0,
                        self.reference,
                    );

                    records.push(rec);
                }
                if self.no_secondary {
                    break;
                }
            }
            if self.no_secondary {
                break;
            }
        }

        if let Some(ref chain_writer) = self.chain_writer {
            chain_writer.finish().expect("finish failed");
        }
        if let Some(ref bounds_writer) = self.bounds_writer {
            bounds_writer.finish().expect("bounds finish failed");
        }

        if records.is_empty() {
            records.push(build_unmapped_record(name, query, quality));
        }

        let elapsed = start.elapsed().as_secs_f64();
        align_time_recorder().record(elapsed);

        if self.seeding_cfg.debug_read_time_tag {
            for rec in &mut records {
                rec.data_mut()
                    .insert(Tag::from([b'X', b'T']), Value::from(elapsed as f32));
            }
        }
        for rec in &records {
            self.writer.write_record(rec)?;
        }

        Ok(())
    }

    fn finish(self) -> std::io::Result<()> {
        self.writer.finish()?;
        // seed_writer and chain_writer are shared across threads via Arc+OnceLock;
        // finishing them here would race with other threads still writing.
        // They are flushed when the last Arc is dropped at process exit.
        Ok(())
    }
}

/// Compute the query and reference slice boundaries for the gap between two consecutive seeds,
/// returning `(qs, qe, rs, re, trim)` where:
/// - `query[qs..qe]` is the query gap sequence
/// - `ref[rs..re]`   is the reference gap sequence (forward-strand coords; caller RC's for reverse)
/// - `trim`          is the number of bases trimmed from the leading edge of rhs_seed to resolve
///                   any overlap, used to shorten `rhs_seed.from_perfect_match` by the caller
///
/// Returns `None` if the gap is empty in both query and ref (nothing to align).
pub fn gap_regions<S: Seed>(
    lhs: &S,
    rhs: &S,
    k: usize,
) -> Option<(usize, usize, usize, usize, usize)> {
    let qs = lhs.read_end(k) as usize;
    let qe = rhs.read_start() as usize;
    let qg = (qe as isize) - (qs as isize);

    // For forward strand: gap ref region is [lhs.ref_end .. rhs.ref_start].
    // For reverse strand: seeds run ref-descending as read_pos increases, so
    //   lhs (lower read_pos) has higher ref and rhs has lower ref.
    //   Gap ref region is [rhs.ref_end .. lhs.ref_start].
    let (rs, re) = if lhs.is_reverse() {
        (rhs.ref_end(k) as usize, lhs.ref_start() as usize)
    } else {
        (lhs.ref_end(k) as usize, rhs.ref_start() as usize)
    };
    let rg = (re as isize) - (rs as isize);

    // If both gaps are zero there is nothing to align (seeds abut perfectly).
    if qg == 0 && rg == 0 {
        return None;
    }

    // Trim resolves overlap: the number of bases to advance the rhs seed's leading
    // edge in *read* space (qe += trim) and to correspondingly shrink the ref gap.
    let trim = -(qg.min(rg).min(0)) as usize;

    // Advance query rhs boundary.
    let qe = qe + trim;

    // Advance the ref boundary closest to the rhs seed by `trim` to eliminate the overlap.
    // Forward: gap is [lhs.ref_end .. rhs.ref_start]; rhs boundary is `re`; re += trim.
    // Reverse: gap is [rhs.ref_end .. lhs.ref_start]; rhs seed sits at the rs end, but the
    //   boundary that needs to advance to close the overlap is also `re` (lhs.ref_start),
    //   because moving re upward tightens the upper edge of the gap to match the query trim.
    let re = re + trim;

    Some((qs, qe, rs, re, trim))
}

impl<'a> ExplanatoryAligner<'a> {
    /// Score the seedless gap between two seeds in bits by aligning it.
    fn gap_bits(
        &mut self,
        lhs_read_right: u32,
        rhs_read_left: u32,
        lhs_ref_right: u32,
        rhs_ref_left: u32,
        chrom_id: u32,
        is_reverse: bool,
        query: &[u8],
    ) -> Option<f64> {
        let aln = self.align_gap_bounds(
            lhs_read_right,
            rhs_read_left,
            lhs_ref_right,
            rhs_ref_left,
            chrom_id,
            is_reverse,
            query,
        )?;
        Some(alignment_bits(&aln.cigar, &config::get().chaining))
    }

    /// Align the gap between two seeds given their pre-computed effective boundaries.
    ///
    /// `lhs_right` is the right bound of the lhs seed (read and ref coords of its
    /// effective trailing edge); `rhs_left` is the left bound of the rhs seed.
    /// Returns an empty alignment if the gap is empty in both query and ref,
    /// and `None` only if alignment fails.
    fn align_gap_bounds(
        &mut self,
        lhs_read_right: u32,
        rhs_read_left: u32,
        lhs_ref_right: u32,
        rhs_ref_left: u32,
        chrom_id: u32,
        is_reverse: bool,
        query: &[u8],
    ) -> Option<Alignment> {
        let qs = lhs_read_right as usize;
        let qe = rhs_read_left as usize;
        let (rs, re) = (lhs_ref_right as usize, rhs_ref_left as usize);

        let qg = qe as isize - qs as isize;
        let rg = re as isize - rs as isize;

        if qg == 0 && rg == 0 {
            return Some(Alignment::default());
        }

        // Negative gaps shouldn't reach here — bounds were resolved by compute_chain_bounds.
        assert!(qg >= 0, "negative query gap: qg={qg} qs={qs} qe={qe} rs={rs} re={re} is_reverse={is_reverse}");
        assert!(rg >= 0, "negative ref gap: rg={rg} qs={qs} qe={qe} rs={rs} re={re} is_reverse={is_reverse}");

        let q = &query[qs..qe];
        let mut ref_rc: Option<Vec<u8>> = None;
        let r = if is_reverse {
            let fwd = self.reference.get_seq(chrom_id as usize, rs, re);
            ref_rc = Some(fwd.iter().rev().map(|&base| complement(base)).collect());
            ref_rc.as_ref().unwrap()
        } else {
            let _ = ref_rc;
            self.reference.get_seq(chrom_id as usize, rs, re)
        };

        // Fast path for short identical sequences.
        if qg == rg && qg < 64 && q == r {
            return Some(Alignment::from_perfect_match(q.len()));
        }

        self.aligner.align(q, r)
    }
}

/// Finalise any debug writers (seed/chain SAM/BAM files) that were opened during
/// alignment.  Must be called after all aligner threads have joined, before
/// process exit, to ensure the BGZF EOF block is written for BAM output.
pub fn finish_debug_writers() -> std::io::Result<()> {
    if let Some(w) = SEED_WRITER.get() {
        w.finish()?;
    }
    if let Some(w) = CHAIN_WRITER.get() {
        w.finish()?;
    }
    Ok(())
}

fn align_time_recorder() -> &'static SimpleSummaryRecorder {
    static RECORDER: OnceLock<&'static SimpleSummaryRecorder> = OnceLock::new();
    RECORDER.get_or_init(|| SimpleSummaryRecorder::new_registered("read_time"))
}

pub struct AlignedSegment {
    read_start: u32,
    read_end: u32,
    chrom_id: u32,
    ref_start: u32,
    ref_end: u32,
    is_reverse: bool,
    alignment: Alignment,
}

impl AlignedSegment {
    pub fn to_record(
        &self,
        name: &str,
        query: &[u8],
        qual: &[u8],
        tags: Vec<(String, TagValue)>,
        mapq: u8,
        is_supplementary: bool,
        is_secondary: bool,
        _reference: &InMemoryReference,
    ) -> RecordBuf {
        let (left_clip, right_clip) = self.clips(query.len() as u32);
        let (left_clip, right_clip) = (left_clip as usize, right_clip as usize);

        // A supplementary record holds only its aligned bases, hard-clipped;
        // the others hold the whole read, soft-clipped, so that the primary
        // carries the read's full sequence as the SAM spec requires (tools
        // such as Sniffles take clipped and inserted bases from it).
        let clip_kind = if is_supplementary { Kind::HardClip } else { Kind::SoftClip };
        let mut cigar_ops: Vec<Op> = Vec::with_capacity(self.alignment.cigar.len() + 2);
        if left_clip > 0 {
            cigar_ops.push(Op::new(clip_kind, left_clip));
        }
        cigar_ops.extend_from_slice(&self.alignment.cigar);
        if right_clip > 0 {
            cigar_ops.push(Op::new(clip_kind, right_clip));
        }
        let cigar: Cigar = cigar_ops.into_iter().collect();

        // SEQ is always taken from the forward-strand query slice.
        // For reverse-strand records IGV RC's the SEQ to compare against the ref.
        let (seq_start, seq_end) = if is_supplementary {
            (self.read_start as usize, self.read_end as usize)
        } else {
            (0, query.len())
        };
        let seq_slice = &query[seq_start..seq_end];
        let qual_slice = &qual[seq_start..seq_end];
        let mut seq_buf: Option<Vec<u8>> = None;
        let mut qual_buf: Option<Vec<u8>> = None;
        let (out_seq, out_qual): (&[u8], &[u8]) = if self.is_reverse {
            seq_buf = Some(seq_slice.iter().rev().map(|&b| complement(b)).collect());
            qual_buf = Some(qual_slice.iter().rev().copied().collect());
            (seq_buf.as_ref().unwrap(), qual_buf.as_ref().unwrap())
        } else {
            let _ = seq_buf;
            let _ = qual_buf;
            (seq_slice, qual_slice)
        };

        let mut flags = Flags::empty();
        if self.is_reverse {
            flags |= Flags::REVERSE_COMPLEMENTED;
        }
        if is_supplementary {
            flags |= Flags::SUPPLEMENTARY;
        }
        if is_secondary {
            flags |= Flags::SECONDARY;
        }

        let mut data_tags: Vec<(Tag, Value)> = Vec::with_capacity(tags.len());
        for (key, value) in tags {
            let bytes = key.as_bytes();
            if bytes.len() == 2 {
                let tag = Tag::from([bytes[0], bytes[1]]);
                let v = match value {
                    TagValue::Str(s) => Value::from(s.as_str()),
                    TagValue::Int(i) => Value::from(i as i32),
                    TagValue::Flt(f) => Value::from(f as f32),
                };
                data_tags.push((tag, v));
            }
        }
        let data: Data = data_tags.into_iter().collect();

        build_record(
            name,
            flags,
            self.chrom_id as usize,
            (self.ref_start + 1) as usize,
            mapq,
            cigar,
            None,
            None,
            &out_seq,
            &out_qual,
            data,
        )
    }

    /// Check that the alignment CIGAR is consistent with the stored read and
    /// reference extents.  Returns `Ok(())` or an error string describing the
    /// mismatch, suitable for logging before a panic or skip.
    pub fn validate(&self) -> Result<(), String> {
        let expected_query = (self.read_end - self.read_start) as usize;
        let actual_query = self.alignment.query_length();
        if actual_query != expected_query {
            return Err(format!(
                "CIGAR query length {} != read extent {} (read {}..{})",
                actual_query, expected_query, self.read_start, self.read_end
            ));
        }
        let expected_ref = (self.ref_end - self.ref_start) as u64;
        let actual_ref = self.alignment.reference_span();
        if actual_ref != expected_ref {
            return Err(format!(
                "CIGAR ref span {} != ref extent {} (ref {}..{})",
                actual_ref, expected_ref, self.ref_start, self.ref_end
            ));
        }
        Ok(())
    }

    /// Validate the alignment against the actual query and reference sequences.
    /// `query` is always the forward-strand read; the ref slice is RC'd internally
    /// for reverse-strand segments, matching the convention used by the aligner.
    /// The read bases of this segment in reference-forward orientation (the
    /// reverse complement for a reverse-strand segment), as the CIGAR (after
    /// reversal for reverse-strand segments) aligns them: SEQ in SAM terms.
    fn forward_query(&self, query: &[u8]) -> Vec<u8> {
        let bases = &query[self.read_start as usize..self.read_end as usize];
        if self.is_reverse {
            bases.iter().rev().map(|&b| complement(b)).collect()
        } else {
            bases.to_vec()
        }
    }

    fn reference_bases<'r>(&self, reference: &'r InMemoryReference) -> &'r [u8] {
        reference.get_seq(self.chrom_id as usize, self.ref_start as usize, self.ref_end as usize)
    }

    /// Left-align the indels and collapse adjacent insertion/deletion pairs
    /// (see [`IndelShifter::normalize_indels`]).  The aligned read and
    /// reference intervals are unchanged.
    pub fn normalize_indels(&mut self, query: &[u8], reference: &InMemoryReference, shifter: &mut IndelShifter) {
        let query_slice = self.forward_query(query);
        let ref_slice = self.reference_bases(reference);
        shifter.normalize_indels(&mut self.alignment, &query_slice, ref_slice);
    }

    pub fn validate_sequences(
        &self,
        query: &[u8],
        reference: &InMemoryReference,
    ) -> Result<(), String> {
        let ref_slice = self.reference_bases(reference);
        let query_slice = self.forward_query(query);
        self.alignment.validate(ref_slice, &query_slice, 0)
    }

    /// The (leading, trailing) clip lengths in the record's orientation: the
    /// reference-forward one, in which a reverse-strand segment's read is
    /// reverse complemented.
    fn clips(&self, read_length: u32) -> (u32, u32) {
        if self.is_reverse {
            (read_length - self.read_end, self.read_start)
        } else {
            (self.read_start, read_length - self.read_end)
        }
    }

    /// This segment's entry in the SA tag of the read's other records:
    /// 1-based position, strand, and CIGAR as its own record has it (soft
    /// clips for the primary, hard for a supplementary).
    pub fn sa_tag_value(
        &self,
        read_length: u32,
        mapq: u8,
        soft_clip: bool,
        reference: &InMemoryReference,
    ) -> String {
        let chrom = reference.chrom_name(self.chrom_id as usize);
        let cigar = self.summary_cigar_string(read_length, soft_clip);
        let nm = self.alignment.edit_distance();
        format!(
            "{},{},{},{},{},{}",
            chrom,
            self.ref_start + 1,
            if self.is_reverse { "-" } else { "+" },
            cigar,
            mapq,
            nm
        )
    }

    /// `cigar` with this segment's clips, in the record's orientation.
    fn clipped_cigar_string(&self, read_length: u32, soft_clip: bool, cigar: String) -> String {
        let clip_char = if soft_clip { 'S' } else { 'H' };
        let (left, right) = self.clips(read_length);
        let mut parts = vec![];
        if left > 0 {
            parts.push(format!("{}{}", left, clip_char));
        }
        parts.push(cigar);
        if right > 0 {
            parts.push(format!("{}{}", right, clip_char));
        }
        parts.join("")
    }

    pub fn cigar_string(&self, read_length: u32, soft_clip: bool) -> String {
        self.clipped_cigar_string(read_length, soft_clip, self.alignment.cigar_string())
    }

    pub fn basic_cigar_string(&self, read_length: u32, soft_clip: bool) -> String {
        self.clipped_cigar_string(read_length, soft_clip, self.alignment.basic_cigar_string())
    }

    pub fn summary_cigar_string(&self, read_length: u32, soft_clip: bool) -> String {
        self.clipped_cigar_string(read_length, soft_clip, self.alignment.summary_cigar_string())
    }
}

#[cfg(test)]
mod tests {
    use super::gap_regions;
    use crate::reads::compound::Seed;

    struct TestSeed {
        read_pos: u32,
        ref_pos: u32,
        is_reverse: bool,
        len: usize,
    }

    impl Seed for TestSeed {
        fn read_start(&self) -> u32 {
            self.read_pos
        }
        fn read_end(&self, k: usize) -> u32 {
            self.read_pos + self.len as u32
        }
        fn ref_start(&self) -> u32 {
            self.ref_pos
        }
        fn ref_end(&self, _k: usize) -> u32 {
            self.ref_pos + self.len as u32
        }
        fn chrom_id(&self) -> u32 {
            0
        }
        fn is_reverse(&self) -> bool {
            self.is_reverse
        }
        fn length(&self, _k: usize) -> usize {
            self.len
        }
        fn multiplicity(&self) -> u32 {
            1
        }
        fn to_string(&self, _k: usize) -> String {
            String::new()
        }
    }

    fn fwd(read_pos: u32, ref_pos: u32, len: usize) -> TestSeed {
        TestSeed {
            read_pos,
            ref_pos,
            is_reverse: false,
            len,
        }
    }

    fn rev(read_pos: u32, ref_pos: u32, len: usize) -> TestSeed {
        // For reverse seeds, ref_pos is the lower ref coordinate of the k-mer.
        // ref_start() = ref_pos, ref_end(k) = ref_pos + len (via default trait impls).
        TestSeed {
            read_pos,
            ref_pos,
            is_reverse: true,
            len,
        }
    }

    const K: usize = 0; // length comes from TestSeed.len, k unused in these seeds

    // Forward strand: clean gap, no overlap
    #[test]
    fn fwd_clean_gap() {
        // lhs: read[100..110] ref[200..210], rhs: read[115..125] ref[215..225]
        // query gap = 5, ref gap = 5, trim = 0
        let lhs = fwd(100, 200, 10);
        let rhs = fwd(115, 215, 10);
        let (qs, qe, rs, re, trim) = gap_regions(&lhs, &rhs, K).unwrap();
        assert_eq!(qs, 110);
        assert_eq!(qe, 115);
        assert_eq!(rs, 210);
        assert_eq!(re, 215);
        assert_eq!(trim, 0);
        assert_eq!(re - rs, 5); // gap ref span matches query gap span
    }

    // Forward strand: 2-base ref overlap resolved by trim
    #[test]
    fn fwd_ref_overlap() {
        // lhs: read[100..110] ref[200..210], rhs: read[112..122] ref[208..218]
        // query gap = 2, ref gap = -2, trim = 2
        let lhs = fwd(100, 200, 10);
        let rhs = fwd(112, 208, 10);
        let (qs, qe, rs, re, trim) = gap_regions(&lhs, &rhs, K).unwrap();
        assert_eq!(trim, 2);
        assert_eq!(qs, 110);
        assert_eq!(qe, 114); // 112 + trim=2
        assert_eq!(rs, 210);
        assert_eq!(re, 210); // 208 + trim=2
        assert_eq!(re as isize - rs as isize, 0); // zero ref gap after trim
    }

    // Forward strand: 2-base query overlap resolved by trim
    #[test]
    fn fwd_query_overlap() {
        // lhs: read[100..110] ref[200..210], rhs: read[108..118] ref[212..222]
        // query gap = -2, ref gap = 2, trim = 2
        let lhs = fwd(100, 200, 10);
        let rhs = fwd(108, 212, 10);
        let (qs, qe, rs, re, trim) = gap_regions(&lhs, &rhs, K).unwrap();
        assert_eq!(trim, 2);
        assert_eq!(qs, 110); // lhs.read_end = 100 + 10, unchanged by trim
        assert_eq!(qe, 110); // 108 + 2
        assert_eq!(rs, 210); // lhs.ref_end = 200 + 10, unchanged by trim
        assert_eq!(re, 214); // 212 + 2
    }

    // Reverse strand: clean gap (lhs has higher ref, rhs has lower ref)
    #[test]
    fn rev_clean_gap() {
        // lhs: read[100..110] ref[300..310] (ref_pos=300, ref_end=310)
        // rhs: read[115..125] ref[285..295] (ref_pos=285, ref_end=295)
        // gap ref region: [rhs.ref_end..lhs.ref_start] = [295..300], span=5
        // gap query: [lhs.read_end..rhs.read_start] = [110..115], span=5
        let lhs = rev(100, 300, 10);
        let rhs = rev(115, 285, 10);
        let (qs, qe, rs, re, trim) = gap_regions(&lhs, &rhs, K).unwrap();
        assert_eq!(qs, 110);
        assert_eq!(qe, 115);
        assert_eq!(rs, 295); // rhs.ref_end = 285+10
        assert_eq!(re, 300); // lhs.ref_start = 300
        assert_eq!(trim, 0);
        assert_eq!(re - rs, 5);
    }

    // Reverse strand: 1-base ref overlap, trim=1
    #[test]
    fn rev_ref_overlap() {
        // lhs: read[100..110] ref[300..310]
        // rhs: read[112..122] ref[299..309] → rhs.ref_end = 309 > lhs.ref_start=300? No.
        // rhs.ref_end = 309, lhs.ref_start = 300: rg = 300-309 = -9 — too much.
        // Try: rhs.ref_end = 301, lhs.ref_start = 300 → rg = -1, trim=1
        // rhs: read[112..122] ref[291..301]
        let lhs = rev(100, 300, 10);
        let rhs = rev(112, 291, 10); // ref_end = 301
        // query gap = 112-110=2, ref gap = 300-301=-1, trim=1
        let (qs, qe, rs, re, trim) = gap_regions(&lhs, &rhs, K).unwrap();
        assert_eq!(trim, 1);
        assert_eq!(qs, 110); // lhs.read_end = 100 + 10
        assert_eq!(qe, 113); // 112 + 1
        assert_eq!(rs, 301); // rhs.ref_end = 291 + 10, unchanged by trim
        assert_eq!(re, 301); // lhs.ref_start=300 + trim=1 → 301
        assert_eq!(re as isize - rs as isize, 0); // zero gap after trim
    }

    #[test]
    fn primary_soft_clipped_with_whole_read_supplementary_hard_clipped() {
        use super::{AlignedSegment, Alignment, Kind};
        let reference = crate::reference::InMemoryReference::load("tests/data/hox.fa", false).unwrap();
        let query = b"AACCGGTTAC";
        let qual = b"ABCDEFGHIJ";
        // (CIGAR ops, SEQ) for read bases 3..8 aligned on each strand.
        let record = |is_reverse: bool, is_supplementary: bool| {
            let segment = AlignedSegment {
                chrom_id: 0,
                read_start: 3,
                read_end: 8,
                ref_start: 100,
                ref_end: 105,
                is_reverse,
                alignment: Alignment::from_perfect_match(5),
            };
            let rec = segment.to_record("r", query, qual, vec![], 60, is_supplementary, false, &reference);
            let ops: Vec<(Kind, usize)> = rec.cigar().as_ref().iter().map(|op| (op.kind(), op.len())).collect();
            (ops, rec.sequence().as_ref().to_vec())
        };
        let s = Kind::SoftClip;
        let h = Kind::HardClip;
        let m = Kind::SequenceMatch;

        assert_eq!(record(false, false), (vec![(s, 3), (m, 5), (s, 2)], b"AACCGGTTAC".to_vec()));
        assert_eq!(record(true, false), (vec![(s, 2), (m, 5), (s, 3)], b"GTAACCGGTT".to_vec()));
        assert_eq!(record(false, true), (vec![(h, 3), (m, 5), (h, 2)], b"CGGTT".to_vec()));
        assert_eq!(record(true, true), (vec![(h, 2), (m, 5), (h, 3)], b"AACCG".to_vec()));
    }

    #[test]
    fn sa_entry_matches_its_record() {
        use super::{AlignedSegment, Alignment};
        let reference = crate::reference::InMemoryReference::load("tests/data/hox.fa", false).unwrap();
        let chrom = reference.chrom_name(0).to_string();
        // Read bases 3..8 of a 10 bp read, at 0-based reference 100..105.
        let segment = |is_reverse: bool| AlignedSegment {
            chrom_id: 0,
            read_start: 3,
            read_end: 8,
            ref_start: 100,
            ref_end: 105,
            is_reverse,
            alignment: Alignment::from_perfect_match(5),
        };
        // The record's POS is 101, and a reverse-strand record's clips are
        // swapped (2 leading, 3 trailing), as its own CIGAR has them.
        assert_eq!(segment(false).sa_tag_value(10, 60, true, &reference), format!("{chrom},101,+,3S5M2S,60,0"));
        assert_eq!(segment(true).sa_tag_value(10, 60, true, &reference), format!("{chrom},101,-,2S5M3S,60,0"));
        assert_eq!(segment(true).sa_tag_value(10, 60, false, &reference), format!("{chrom},101,-,2H5M3H,60,0"));
    }
}
