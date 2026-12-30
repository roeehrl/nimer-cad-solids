use crate::decode::{decode_entity_record_with_ctx, DecodeContext};
use crate::error::SolidError;
use crate::model::{AcisDocument, AcisHeader, RecordToken, StreamFormat};
use crate::report::FileReport;

/// Encodes plain SAT text with R13–R15 `0x5F` byte-wise XOR masking (`b ^ 0x5F`).
/// Because XOR with `0x5F` is a bijection on `0x00..=0xFF`, every character (including spaces,
/// newlines, underscores, and uppercase headers) round-trips losslessly without ambiguity.
pub fn encode_xor_sat(sat_text: &str) -> Vec<u8> {
    sat_text.as_bytes().iter().map(|&b| b ^ 0x5F).collect()
}

/// Decodes a `0x5F` XOR-masked SAT byte stream (or legacy `159 - b` R13–R15 DXF ACIS stream) into UTF-8 SAT text.
/// Returns `(decoded_text, is_masked)`.
pub fn decode_maybe_masked_sat(bytes: &[u8]) -> Result<(String, bool), SolidError> {
    // 1. Plain UTF-8 SAT check
    if let Ok(s) = std::str::from_utf8(bytes) {
        if looks_like_plain_sat(s) {
            return Ok((s.to_string(), false));
        }
    }

    // 2. Full byte-wise `0x5F` XOR mask (`b ^ 0x5F`)
    let xor_all: Vec<u8> = bytes.iter().map(|&b| b ^ 0x5F).collect();
    if let Ok(s) = std::str::from_utf8(&xor_all) {
        if looks_like_plain_sat(s) {
            return Ok((s.to_string(), true));
        }
    }

    // 3. Whitespace-preserving `0x5F` XOR mask (where `\r`, `\n`, `' '`, `\t` were left unmasked)
    let xor_ws: Vec<u8> = bytes
        .iter()
        .map(|&b| {
            if matches!(b, b' ' | b'\t' | b'\r' | b'\n') {
                b
            } else if b == 0x7F {
                b' '
            } else {
                b ^ 0x5F
            }
        })
        .collect();
    if let Ok(s) = std::str::from_utf8(&xor_ws) {
        if looks_like_plain_sat(s) {
            return Ok((s.to_string(), true));
        }
    }

    // 4. R13–R15 DXF printable ASCII complement mask (`159 - b` for `33..=126`, whitespace preserved)
    let dxf_comp: Vec<u8> = bytes
        .iter()
        .map(|&b| if (33..=126).contains(&b) { 159 - b } else { b })
        .collect();
    if let Ok(s) = std::str::from_utf8(&dxf_comp) {
        if looks_like_plain_sat(s) {
            return Ok((s.to_string(), true));
        }
    }

    Err(SolidError::Parse {
        offset: 0,
        message: "input bytes are neither valid UTF-8 SAT nor 0x5F XOR-masked SAT".to_string(),
    })
}

fn looks_like_plain_sat(s: &str) -> bool {
    // Reject streams containing ASCII control characters (other than \t, \n, \r)
    if s.bytes()
        .any(|b| b < 0x20 && !matches!(b, b'\t' | b'\n' | b'\r'))
    {
        return false;
    }
    let trimmed = s.trim_start();
    if trimmed.starts_with("ASM") {
        return true;
    }
    let mut parts = trimmed.split_whitespace();
    let Some(first) = parts.next() else {
        return false;
    };
    let Some(second) = parts.next() else {
        return false;
    };
    first.parse::<u32>().is_ok()
        && second.parse::<usize>().is_ok()
        && (s.contains("End-of-ACIS-data")
            || s.contains("End-of-ASM-data")
            || s.contains("body ")
            || s.contains('#'))
}

/// Parses plain-text SAT into an `AcisDocument` and `FileReport`.
pub fn read_sat_str(input: &str) -> Result<(AcisDocument, FileReport), SolidError> {
    read_sat_internal(input, false)
}

/// Parses SAT bytes (auto-detecting plain text vs R13–R15 `0x5F` XOR-masked SAT).
pub fn read_sat_bytes(bytes: &[u8]) -> Result<(AcisDocument, FileReport), SolidError> {
    let (decoded, was_masked) = decode_maybe_masked_sat(bytes)?;
    read_sat_internal(&decoded, was_masked)
}

fn read_counted_or_plain_string(chars: &[char], idx: &mut usize) -> String {
    while *idx < chars.len() && matches!(chars[*idx], ' ' | '\t') {
        *idx += 1;
    }
    if *idx >= chars.len() || matches!(chars[*idx], '\r' | '\n') {
        return String::new();
    }
    if chars[*idx] == '@' {
        *idx += 1;
        let start_num = *idx;
        while *idx < chars.len() && chars[*idx].is_ascii_digit() {
            *idx += 1;
        }
        let len_str: String = chars[start_num..*idx].iter().collect();
        if let Ok(count) = len_str.parse::<usize>() {
            // Skip single separator space after `@<count>`
            if *idx < chars.len() && chars[*idx] == ' ' {
                *idx += 1;
            }
            let end = (*idx + count).min(chars.len());
            let out: String = chars[*idx..end].iter().collect();
            *idx = end;
            return out;
        }
    }
    // Support bare `<len> <text>` counted strings in SAT header line 2
    // (e.g. `9 Reference 20 ASM 232.6.0.65535 NT 24 Wed Sep  9 17:32:36 2026`).
    if chars[*idx].is_ascii_digit() {
        let save = *idx;
        let start_num = *idx;
        while *idx < chars.len() && chars[*idx].is_ascii_digit() {
            *idx += 1;
        }
        if *idx < chars.len() && chars[*idx] == ' ' {
            let len_str: String = chars[start_num..*idx].iter().collect();
            if let Ok(count) = len_str.parse::<usize>() {
                *idx += 1; // skip single separator space
                let end = (*idx + count).min(chars.len());
                let out: String = chars[*idx..end].iter().collect();
                *idx = end;
                return out;
            }
        }
        *idx = save;
    }
    let start = *idx;
    while *idx < chars.len() && !chars[*idx].is_whitespace() {
        *idx += 1;
    }
    chars[start..*idx].iter().collect()
}

fn read_sat_internal(
    input: &str,
    was_masked: bool,
) -> Result<(AcisDocument, FileReport), SolidError> {
    let mut lines = input
        .lines()
        .map(str::trim_end)
        .filter(|l| !l.trim().is_empty());

    // Line 1: `<version> <num_records> <num_entities> <flags>` (or `ASM <ver> ...`)
    let line1 = lines.next().ok_or_else(|| SolidError::Parse {
        offset: 0,
        message: "empty SAT stream".to_string(),
    })?;
    let mut is_asm = false;
    let mut l1_parts = line1.split_whitespace();
    let first_tok = l1_parts.next().unwrap_or("");
    let version: u32 = if first_tok == "ASM" {
        is_asm = true;
        l1_parts
            .next()
            .and_then(|t| t.parse().ok())
            .unwrap_or(21800)
    } else {
        first_tok.parse().map_err(|_| SolidError::Parse {
            offset: 0,
            message: format!("invalid SAT version token '{first_tok}'"),
        })?
    };
    let num_records: usize = l1_parts.next().and_then(|t| t.parse().ok()).unwrap_or(0);
    let num_entities: usize = l1_parts.next().and_then(|t| t.parse().ok()).unwrap_or(1);
    let flags: u32 = l1_parts.next().and_then(|t| t.parse().ok()).unwrap_or(0);

    // Legacy ACIS v106 SAT omits header lines 2 and 3 and begins records immediately on line 2.
    let mut header_lines_consumed = 1usize;
    let line2_opt = lines.next();
    let is_v106_headerless = line2_opt.is_some_and(|l2| {
        let t = l2.trim_start();
        t.contains('#') || t.starts_with("body ") || t.starts_with('-')
    });

    let (product_id, acis_version, date, mm_per_unit, resabs, resnor) = if is_v106_headerless {
        (
            String::new(),
            format!("ACIS {version}"),
            String::new(),
            1.0,
            1.0e-6,
            1.0e-10,
        )
    } else {
        // Line 2: `@len product_id @len acis_version @len date` (or bare `<len> ...`)
        let line2 = line2_opt.ok_or_else(|| SolidError::Parse {
            offset: 1,
            message: "missing SAT header line 2 (product/version/date)".to_string(),
        })?;
        header_lines_consumed += 1;
        let l2_chars: Vec<char> = line2.chars().collect();
        let mut c2 = 0usize;
        let product_id = read_counted_or_plain_string(&l2_chars, &mut c2);
        let acis_version = read_counted_or_plain_string(&l2_chars, &mut c2);
        let date = read_counted_or_plain_string(&l2_chars, &mut c2);
        if acis_version.starts_with("ASM") {
            is_asm = true;
        }

        // Line 3: `<mm_per_unit> <resabs> <resnor>` (or 2 floats `<resabs> <resnor>` in very old SAT)
        let line3 = lines.next().ok_or_else(|| SolidError::Parse {
            offset: 2,
            message: "missing SAT header line 3 (units/resabs/resnor)".to_string(),
        })?;
        header_lines_consumed += 1;
        let l3_nums: Vec<f64> = line3
            .split_whitespace()
            .filter_map(|t| t.parse::<f64>().ok())
            .collect();
        let (mm_per_unit, resabs, resnor) = match l3_nums.as_slice() {
            [u, ra, rn, ..] => (*u, ra.abs(), rn.abs()),
            [ra, rn] => (1.0, ra.abs(), rn.abs()),
            _ => (1.0, 1.0e-6, 1.0e-10),
        };
        (product_id, acis_version, date, mm_per_unit, resabs, resnor)
    };

    // Reconstruct the body section from `input` by skipping consumed header non-empty lines
    let mut non_empty_seen = 0usize;
    let mut body_byte_start = 0usize;
    for line in input.split_inclusive('\n') {
        if !line.trim().is_empty() {
            non_empty_seen += 1;
        }
        body_byte_start += line.len();
        if non_empty_seen == header_lines_consumed {
            break;
        }
    }
    let body_text = &input[body_byte_start.min(input.len())..];

    let format = if was_masked {
        StreamFormat::SatXor
    } else if is_asm {
        StreamFormat::Asm
    } else {
        StreamFormat::Sat
    };

    let header = AcisHeader {
        version,
        num_records,
        num_entities,
        flags,
        product_id,
        acis_version,
        date,
        mm_per_unit,
        resabs,
        resnor,
        format,
    };

    let mut report = FileReport::new(format.as_str(), version.to_string(), "read");
    let raw_records = lex_sat_records(body_text)?;

    // Determine max index so explicitly numbered (`-0`, `-5`, ...) or sequential records map cleanly.
    let mut entries: Vec<Option<(String, Vec<RecordToken>)>> =
        Vec::with_capacity(raw_records.len());
    for (seq_idx, (explicit_id, type_name, tokens)) in raw_records.into_iter().enumerate() {
        let target_id = explicit_id.unwrap_or(seq_idx);
        if entries.len() <= target_id {
            entries.resize(target_id + 1, None);
        }
        entries[target_id] = Some((type_name, tokens));
    }

    let mut doc = AcisDocument::new(header);
    doc.records.reserve(entries.len());
    let mut ctx = DecodeContext::new(version, false);

    for (id, slot) in entries.into_iter().enumerate() {
        if let Some((type_name, tokens)) = slot {
            let rec =
                decode_entity_record_with_ctx(id, &type_name, &tokens, &mut ctx, &mut report)?;
            doc.records.push(rec);
        } else {
            // Keep sparse slot placeholder if explicit indices skipped a number
            let rec = decode_entity_record_with_ctx(id, "null-slot", &[], &mut ctx, &mut report)?;
            doc.records.push(rec);
        }
    }

    Ok((doc, report))
}

type RawSatRecord = (Option<usize>, String, Vec<RecordToken>);

/// Lexes the body portion of a SAT file into `(explicit_index, type_name, tokens_before_hash)`.
fn lex_sat_records(body_text: &str) -> Result<Vec<RawSatRecord>, SolidError> {
    let chars: Vec<char> = body_text.chars().collect();
    let n = chars.len();
    let mut i = 0usize;
    let mut records = Vec::new();

    loop {
        while i < n && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= n {
            break;
        }

        // Read first token of record (either `-<index>`, `End-of-ACIS-data`, `End-of-ASM-data`, `Begin-of-ACIS-history-data`, or `<type_name>`).
        let first = lex_word(&chars, &mut i);
        if first.is_empty() {
            break;
        }
        if first.starts_with("End-of-ACIS-data")
            || first.starts_with("End-of-ASM-data")
            || first.starts_with("Begin-of-ACIS-history-data")
        {
            break;
        }

        let (explicit_id, type_name) = if let Some(rest) = first.strip_prefix('-') {
            if let Ok(idx) = rest.parse::<usize>() {
                while i < n && chars[i].is_whitespace() {
                    i += 1;
                }
                let tname = lex_word(&chars, &mut i);
                (Some(idx), tname)
            } else {
                (None, first)
            }
        } else {
            (None, first)
        };

        if type_name.is_empty() {
            break;
        }

        let mut tokens = Vec::new();
        loop {
            while i < n && chars[i].is_whitespace() {
                i += 1;
            }
            if i >= n {
                return Err(SolidError::Parse {
                    offset: i,
                    message: format!("unterminated SAT record '{type_name}' (missing '#')"),
                });
            }
            let ch = chars[i];
            if ch == '#' {
                i += 1;
                break;
            } else if ch == '{' {
                tokens.push(RecordToken::BraceOpen);
                i += 1;
            } else if ch == '}' {
                tokens.push(RecordToken::BraceClose);
                i += 1;
            } else if ch == '@' {
                // `@<count> <exact_chars>`
                i += 1;
                let num_start = i;
                while i < n && chars[i].is_ascii_digit() {
                    i += 1;
                }
                let count_str: String = chars[num_start..i].iter().collect();
                let count: usize = count_str.parse().map_err(|_| SolidError::Parse {
                    offset: num_start,
                    message: format!("invalid @string length '{count_str}'"),
                })?;
                if i < n && chars[i] == ' ' {
                    i += 1;
                }
                let end = (i + count).min(n);
                let s: String = chars[i..end].iter().collect();
                i = end;
                tokens.push(RecordToken::StringLit(s));
            } else if ch == '$' {
                i += 1;
                let word = lex_word(&chars, &mut i);
                let ptr: i64 = word.parse().map_err(|_| SolidError::Parse {
                    offset: i,
                    message: format!("invalid entity pointer '${word}'"),
                })?;
                tokens.push(RecordToken::Pointer(ptr));
            } else {
                let word = lex_word(&chars, &mut i);
                if word == "T" || word == "TRUE" {
                    tokens.push(RecordToken::Bool(true));
                } else if word == "F" || word == "FALSE" {
                    tokens.push(RecordToken::Bool(false));
                } else if !word.contains('.')
                    && !word.contains('e')
                    && !word.contains('E')
                    && word.parse::<i64>().is_ok()
                {
                    tokens.push(RecordToken::Int(word.parse::<i64>().unwrap()));
                } else if let Ok(fv) = word.parse::<f64>() {
                    tokens.push(RecordToken::Float(fv));
                } else {
                    tokens.push(RecordToken::Ident(word));
                }
            }
        }

        records.push((explicit_id, type_name, tokens));
    }

    Ok(records)
}

fn lex_word(chars: &[char], i: &mut usize) -> String {
    let start = *i;
    while *i < chars.len() {
        let c = chars[*i];
        if c.is_whitespace() || matches!(c, '#' | '{' | '}') {
            break;
        }
        *i += 1;
    }
    chars[start..*i].iter().collect()
}
