// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast), taken from susie_fast. See LICENSE and THIRD_PARTY.md.
//! Reading a window out of a bgzip-compressed, tabix-indexed table without the tabix program.
//!
//! Only what batch fine-mapping needs: point records (one position per line), a `.tbi` index,
//! and the query "all lines of chromosome C with start <= position <= end". The linear index of
//! the .tbi gives the file offset of the first record in each 16 kb window; reading starts there
//! and stops at the first record past the end. The lines returned are the ones
//! `tabix file C:start-end` prints (checked against tabix in validation/06_tabix_reader.sh).
use std::collections::HashMap;
use std::fs::File;
use std::io::Read;
use crate::pread::ReadAt;

/// For COLOC_FAST_PROFILE: the time spent inflating blocks and the bytes that came out.
pub static PROFILE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub static INFLATE_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static INFLATE_BYTES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub struct Tbi {
    col_seq: usize, col_beg: usize, meta: u8, zero_based: bool,
    refs: HashMap<String, usize>,
    /// per reference: linear index (virtual offsets) and the smallest chunk start
    linear: Vec<Vec<u64>>, first: Vec<u64>,
}

fn rd_i32(b: &[u8], o: &mut usize) -> Result<i32, String> {
    let v = b.get(*o..*o + 4).ok_or("index is truncated")?; *o += 4;
    Ok(i32::from_le_bytes(v.try_into().unwrap()))
}
fn rd_u64(b: &[u8], o: &mut usize) -> Result<u64, String> {
    let v = b.get(*o..*o + 8).ok_or("index is truncated")?; *o += 8;
    Ok(u64::from_le_bytes(v.try_into().unwrap()))
}

impl Tbi {
    pub fn load(data_path: &str) -> Result<Tbi, String> {
        let path = format!("{data_path}.tbi");
        let raw = std::fs::read(&path).map_err(|e| format!("cannot read the index {path}: {e} (the table must be bgzip-compressed and indexed with tabix)"))?;
        let mut b = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut b).map_err(|e| format!("{path}: {e}"))?;
        if b.len() < 36 || &b[..4] != b"TBI\x01" { return Err(format!("{path} is not a tabix index")); }
        let mut o = 4;
        let n_ref = rd_i32(&b, &mut o)?;
        // every count below is followed by at least that many bytes, so a count beyond the size of the index is damage
        let count = |v: i32| -> Result<usize, String> { if v < 0 || v as usize > b.len() { Err(format!("{path} is damaged")) } else { Ok(v as usize) } };
        let n_ref = count(n_ref)?;
        let format = rd_i32(&b, &mut o)?;
        let col_seq = rd_i32(&b, &mut o)? as usize;
        let col_beg = rd_i32(&b, &mut o)? as usize;
        let _col_end = rd_i32(&b, &mut o)?;
        let meta = rd_i32(&b, &mut o)? as u8;
        let _skip = rd_i32(&b, &mut o)?;
        let l_nm = count(rd_i32(&b, &mut o)?)?;
        let names = b.get(o..o + l_nm).ok_or("index is truncated")?; o += l_nm;
        let refs: HashMap<String, usize> = names.split(|&c| c == 0).filter(|s| !s.is_empty()).enumerate()
            .map(|(i, s)| (String::from_utf8_lossy(s).to_string(), i)).collect();
        let (mut linear, mut first) = (Vec::with_capacity(n_ref), Vec::with_capacity(n_ref));
        for _ in 0..n_ref {
            let n_bin = count(rd_i32(&b, &mut o)?)?;
            let mut min_beg = u64::MAX;
            for _ in 0..n_bin {
                let bin = rd_i32(&b, &mut o)? as u32;
                let n_chunk = count(rd_i32(&b, &mut o)?)?;
                for _ in 0..n_chunk {
                    let beg = rd_u64(&b, &mut o)?; let _end = rd_u64(&b, &mut o)?;
                    if bin != 37450 && beg < min_beg { min_beg = beg; } // 37450 is the metadata pseudo-bin
                }
            }
            let n_intv = count(rd_i32(&b, &mut o)?)?;
            let mut l = Vec::with_capacity(n_intv);
            for _ in 0..n_intv { l.push(rd_u64(&b, &mut o)?); }
            linear.push(l); first.push(min_beg);
        }
        if col_seq == 0 || col_beg == 0 { return Err(format!("{path}: unexpected column layout")); }
        Ok(Tbi { col_seq: col_seq - 1, col_beg: col_beg - 1, meta, zero_based: format & 0x10000 != 0, refs, linear, first })
    }

    /// The lines of `chr` with start <= position <= end (1-based, inclusive), without newlines.
    pub fn query(&self, file: &File, chr: &str, start: u64, end: u64) -> Result<Vec<Vec<u8>>, String> {
        let mut out = Vec::new();
        self.query_each(file, chr, start, end, |line| { out.push(line.to_vec()); Ok(()) })?;
        Ok(out)
    }

    /// Calls `take` on every line of `chr` with start <= position <= end, in file order. Nothing
    /// but the line at hand is held, so a window of a table that lists many phenotypes costs no
    /// more memory than the rows the caller keeps.
    pub fn query_each(&self, file: &File, chr: &str, start: u64, end: u64, mut take: impl FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> {
        // the table may name chromosomes with or without "chr"
        let bare = chr.strip_prefix("chr").unwrap_or(chr);
        let with = format!("chr{bare}");
        let Some((chr, &rid)) = [chr, bare, with.as_str()].iter().find_map(|c| self.refs.get_key_value(*c)) else { return Ok(()) };
        let chr = chr.as_str();
        let lin = &self.linear[rid];
        let win = (start.max(1) - 1) >> 14;
        if self.first[rid] == u64::MAX { return Ok(()); }
        // the first record at or after this window; an unset entry falls back towards the start
        let mut voff = self.first[rid];
        if (win as usize) < lin.len() {
            let mut w = win as usize;
            loop {
                if lin[w] != 0 { voff = lin[w].max(self.first[rid]); break; }
                if w == 0 { break; }
                w -= 1;
            }
        } else if !lin.is_empty() {
            // beyond the last window that holds a record of this chromosome: start at the last one
            voff = lin[lin.len() - 1].max(self.first[rid]);
        }
        let (mut coff, mut uoff) = (voff >> 16, (voff & 0xffff) as usize);
        let mut line: Vec<u8> = Vec::new();
        // the file is read in pieces of 1 MiB (one request instead of two per block, which matters
        // on a network file system); `buf` holds the bytes from `buf_at` on
        const PIECE: usize = 1 << 20;
        let mut buf: Vec<u8> = Vec::new();
        let mut buf_at = coff;
        let mut at_end = false;
        let mut data: Vec<u8>;
        'blocks: loop {
            // one BGZF block: gzip header with the BC extra field holding the block size
            let mut have = (buf_at + buf.len() as u64).saturating_sub(coff) as usize;
            let mut need = 18usize;
            loop {
                if have < need && !at_end {
                    // keep what is left of the buffer from this block on, and read on
                    let from = (coff - buf_at) as usize;
                    buf.drain(..from.min(buf.len()));
                    buf_at = coff;
                    let old = buf.len();
                    buf.resize(old + PIECE, 0);
                    let mut got = 0usize;
                    while got < PIECE {
                        match file.read_at(&mut buf[old + got..], buf_at + (old + got) as u64) {
                            Ok(0) => { at_end = true; break; }
                            Ok(k) => got += k,
                            Err(e) => return Err(format!("reading a block: {e}")),
                        }
                    }
                    buf.truncate(old + got);
                    have = buf.len();
                    continue;
                }
                if need == 18 && have >= 18 {
                    let h = &buf[(coff - buf_at) as usize..];
                    if h[0] != 31 || h[1] != 139 || h[10] != 6 || h[11] != 0 || h[12] != b'B' || h[13] != b'C' {
                        return Err(if coff == 0 { "the table is not bgzip-compressed (compress it with bgzip, not gzip)".to_string() }
                                   else { "the index points at something that is not a bgzip block: the .tbi does not belong to this table (index it again with tabix)".to_string() });
                    }
                    need = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
                    if need < 26 { return Err("a compressed block is damaged".into()); }
                    continue;
                }
                break;
            }
            if have == 0 {
                // The end of the file. bgzip closes a file with an empty block; without it the
                // table was cut off and the rows of this window may be incomplete.
                const EOF_BLOCK: [u8; 28] = [31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0];
                let mut tail = [0u8; 28];
                let complete = coff >= 28 && file.read_exact_at(&mut tail, coff - 28).is_ok() && tail == EOF_BLOCK;
                if !complete { return Err("the table ends without bgzip's end-of-file block: it is truncated".into()); }
                break;
            }
            if have < need { return Err("the table ends in the middle of a block: it is truncated".into()); }
            let bsize = need;
            let block = &buf[(coff - buf_at) as usize..(coff - buf_at) as usize + bsize];
            let isize = u32::from_le_bytes(block[bsize - 4..].try_into().unwrap()) as usize;
            let t0 = if PROFILE.load(std::sync::atomic::Ordering::Relaxed) { Some(std::time::Instant::now()) } else { None };
            data = if isize > 0 {
                let opt = zune_inflate::DeflateOptions::default().set_size_hint(isize).set_limit(isize).set_confirm_checksum(false);
                let d = zune_inflate::DeflateDecoder::new_with_options(&block[18..bsize - 8], opt).decode_deflate().map_err(|e| format!("decompressing a block: {e:?}"))?;
                if d.len() != isize { return Err("a compressed block is damaged".into()); }
                d
            } else { Vec::new() };
            if let Some(t0) = t0 { INFLATE_NS.fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed); INFLATE_BYTES.fetch_add(data.len() as u64, std::sync::atomic::Ordering::Relaxed); }
            let mut pos = uoff.min(data.len());
            uoff = 0;
            while pos < data.len() {
                let nl = memchr::memchr(b'\n', &data[pos..]);
                match nl {
                    None => { line.extend_from_slice(&data[pos..]); pos = data.len(); }
                    Some(k) => {
                        // a line that lies within the block is used where it is; only one that began
                        // in the block before is put together in `line`
                        let whole: &[u8] = if line.is_empty() { &data[pos..pos + k] } else { line.extend_from_slice(&data[pos..pos + k]); &line };
                        pos += k + 1;
                        let whole = if whole.last() == Some(&b'\r') { &whole[..whole.len() - 1] } else { whole };
                        if !whole.is_empty() && whole[0] != self.meta {
                            let (mut c_seq, mut c_beg): (&[u8], &[u8]) = (&[], &[]);
                            let (mut i, mut from) = (0usize, 0usize);
                            let last = self.col_seq.max(self.col_beg);
                            for tab in memchr::memchr_iter(b'\t', whole).chain(std::iter::once(whole.len())) {
                                if i == self.col_seq { c_seq = &whole[from..tab]; }
                                if i == self.col_beg { c_beg = &whole[from..tab]; }
                                if i >= last { break; }
                                i += 1; from = tab + 1;
                            }
                            // records are sorted, so another chromosome means this one is finished
                            if c_seq != chr.as_bytes() { break 'blocks; }
                            let mut p = 0u64;
                            if c_beg.is_empty() || c_beg.len() > 18 { return Err("a position in the table is not an integer".into()); }
                            for &c in c_beg { if !c.is_ascii_digit() { return Err("a position in the table is not an integer".into()); } p = 10 * p + (c - b'0') as u64; }
                            let p = if self.zero_based { p + 1 } else { p };
                            if p > end { break 'blocks; }
                            if p >= start { take(whole)?; }
                        }
                        line.clear();
                    }
                }
            }
            coff += bsize as u64;
        }
        Ok(())
    }
}
