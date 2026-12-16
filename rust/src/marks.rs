//! What a read tile draws of each read, worked out for a whole tile at once (the
//! Python per-read version spent most of a first tile draw on long reads).

use crate::bam::Rec;

#[derive(Default)]
pub struct Marks {
    pub bar_off: Vec<i64>,
    pub bs: Vec<i64>,
    pub be: Vec<i64>,
    pub gap_off: Vec<i64>,
    pub gs: Vec<i64>,
    pub ge: Vec<i64>,
    pub gk: Vec<i8>,
    pub mm_off: Vec<i64>,
    pub mp: Vec<i64>,
    pub mc: Vec<i8>,
    pub ms: Vec<i8>,
    pub ins_off: Vec<i64>,
    pub ip: Vec<i64>,
    pub il: Vec<i64>,
    pub clip_l: Vec<i64>,
    pub clip_r: Vec<i64>,
    /// per read: FLAG, MAPQ and whether it carries base modifications (MM / Mm),
    /// so colours, faint reads and the modification pass need no Python per read
    pub flag: Vec<u16>,
    pub mapq: Vec<u8>,
    pub has_mm: Vec<u8>,
}

/// Opacity step (0-8) of a mismatch for its base quality: faint below 5, full from 20
/// (``alignment_style.quality_alpha``, then ``rint(alpha * 8)``).
fn quality_step(q: u8) -> i8 {
    let q = q as f64;
    let alpha = if q >= 20.0 { 1.0 } else if q < 5.0 { 0.15 } else { 0.15 + 0.85 * (q - 5.0) / 15.0 };
    (alpha * 8.0).round_ties_even() as i8
}

fn base_code(b: u8) -> i8 {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'N' => 4,
        _ => 5,
    }
}

/// All records, on every core (long reads: millions of bases to compare), joined in
/// record order.
pub fn read_marks(records: &[&[u8]], refb: &[u8], with_ref: bool, gap_over: i64,
                  by_quality: bool) -> Marks {
    use rayon::prelude::*;
    let parts: Vec<Marks> = records
        .par_chunks(64.max(records.len() / 64 + 1))
        .map(|c| marks_of(c, refb, with_ref, gap_over, by_quality))
        .collect();
    let mut m = Marks::default();
    m.bar_off.push(0);
    m.gap_off.push(0);
    m.mm_off.push(0);
    m.ins_off.push(0);
    for p in parts {
        let (b, g, mm, i) = (m.bs.len() as i64, m.gs.len() as i64, m.mp.len() as i64,
                             m.ip.len() as i64);
        m.bar_off.extend(p.bar_off[1..].iter().map(|x| x + b));
        m.gap_off.extend(p.gap_off[1..].iter().map(|x| x + g));
        m.mm_off.extend(p.mm_off[1..].iter().map(|x| x + mm));
        m.ins_off.extend(p.ins_off[1..].iter().map(|x| x + i));
        m.bs.extend(p.bs);
        m.be.extend(p.be);
        m.gs.extend(p.gs);
        m.ge.extend(p.ge);
        m.gk.extend(p.gk);
        m.mp.extend(p.mp);
        m.mc.extend(p.mc);
        m.ms.extend(p.ms);
        m.ip.extend(p.ip);
        m.il.extend(p.il);
        m.clip_l.extend(p.clip_l);
        m.clip_r.extend(p.clip_r);
        m.flag.extend(p.flag);
        m.mapq.extend(p.mapq);
        m.has_mm.extend(p.has_mm);
    }
    m
}

fn marks_of(records: &[&[u8]], refb: &[u8], with_ref: bool, gap_over: i64,
            by_quality: bool) -> Marks {
    let mut m = Marks::default();
    m.bar_off.push(0);
    m.gap_off.push(0);
    m.mm_off.push(0);
    m.ins_off.push(0);
    let n_ref = refb.len() as i64;
    let mut blocks: Vec<(i64, i64)> = Vec::new();
    let mut splices: Vec<i64> = Vec::new();
    let mut hits: Vec<(i64, u8, i64)> = Vec::new();
    for data in records {
        let rec = Rec(data);
        m.flag.push(rec.flag());
        m.mapq.push(rec.mapq());
        m.has_mm.push((rec.aux_find(b"MM").is_some() || rec.aux_find(b"Mm").is_some()) as u8);
        let cig = rec.cigar();
        let start = rec.pos();
        // pysam get_blocks; none: the read's whole span (BamItem.ref_blocks)
        blocks.clear();
        rec.blocks(&mut blocks);
        if blocks.is_empty() {
            blocks.push((start, rec.end()));
        }
        // splice starts (CIGAR N)
        splices.clear();
        let mut pos = start;
        for &(op, n) in &cig {
            if op == 3 {
                splices.push(pos);
            }
            if matches!(op, 0 | 2 | 3 | 7 | 8) {
                pos += n as i64;
            }
        }
        // bars and gaps (``_gap_plan``)
        if blocks.len() < 2 {
            m.bs.push(blocks[0].0);
            m.be.push(blocks[0].1);
        } else {
            let mut cur = blocks[0];
            for w in blocks.windows(2) {
                let (e0, (s1, e1)) = (w[0].1, w[1]);
                if s1 <= e0 {
                    m.bs.push(cur.0);
                    m.be.push(cur.1);
                    cur = (s1, e1);
                    continue;
                }
                let big = gap_over >= 0 && s1 - e0 > gap_over;
                let kind = if splices.contains(&e0) {
                    if big { 1 } else { 2 }
                } else if big {
                    0
                } else {
                    3
                };
                if kind == 3 {
                    cur.1 = e1;
                } else {
                    m.bs.push(cur.0);
                    m.be.push(cur.1);
                    cur = (s1, e1);
                }
                m.gs.push(e0);
                m.ge.push(s1);
                m.gk.push(kind);
            }
            m.bs.push(cur.0);
            m.be.push(cur.1);
        }
        m.bar_off.push(m.bs.len() as i64);
        m.gap_off.push(m.gs.len() as i64);
        // insertions and soft clips (``cigar_extras`` / ``alignment_style.clips``)
        let mut r = start;
        for &(op, n) in &cig {
            match op {
                0 | 2 | 3 | 7 | 8 => r += n as i64,
                1 => {
                    m.ip.push(r);
                    m.il.push(n as i64);
                }
                _ => {}
            }
        }
        m.ins_off.push(m.ip.len() as i64);
        m.clip_l.push(if !cig.is_empty() && cig[0].0 == 4 { cig[0].1 as i64 } else { 0 });
        m.clip_r.push(if cig.len() > 1 && cig[cig.len() - 1].0 == 4 {
            cig[cig.len() - 1].1 as i64
        } else {
            0
        });
        // mismatches (the ``mismatches`` function, then ``_mismatch_arrays``)
        if with_ref {
            hits.clear();
            let n_q = rec.l_seq() as i64;
            if n_q > 0 {
                let seq = rec.seq_bytes();
                let (mut rp, mut q) = (start, 0i64);
                for &(op, l) in &cig {
                    let l = l as i64;
                    match op {
                        0 | 7 | 8 => {
                            let n = ((rp + l).min(n_ref) - rp).min(n_q - q);
                            for j in 0..n.max(0) {
                                let qb = seq[(q + j) as usize].to_ascii_uppercase();
                                let rb = refb[(rp + j) as usize];
                                if qb != rb && qb != b'N' && rb != b'N' {
                                    hits.push((rp + j, qb, q + j));
                                }
                            }
                            rp += l;
                            q += l;
                        }
                        1 | 4 => q += l,
                        2 | 3 => rp += l,
                        _ => {}
                    }
                }
                hits.sort_unstable();
            }
            let quals = if by_quality { rec.qual() } else { None };
            for &(p, b, k) in &hits {
                m.mp.push(p);
                m.mc.push(base_code(b));
                let step = match quals {
                    Some(qs) if k >= 0 && (k as usize) < qs.len() => quality_step(qs[k as usize]),
                    _ => 8,
                };
                m.ms.push(step);
            }
        }
        m.mm_off.push(m.mp.len() as i64);
    }
    m
}
