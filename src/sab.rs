use crate::decode::{decode_entity_record_with_ctx, DecodeContext};
use crate::error::SolidError;
use crate::model::{AcisDocument, AcisHeader, RecordToken, StreamFormat};
use crate::report::FileReport;

/// Binary SAB magic prefix for ACIS v400–v23200+.
pub const SAB_MAGIC_ACIS: &[u8; 15] = b"ACIS BinaryFile";
/// Binary ASM magic prefix for ShapeManager v20800–v23200+.
pub const SAB_MAGIC_ASM: &[u8; 14] = b"ASM BinaryFile";
/// Binary ASM v4 (32-bit pointer/header alignment) magic prefix.
pub const SAB_MAGIC_ASM4: &[u8; 15] = b"ASM BinaryFile4";
/// Binary ASM v8 (64-bit header tag) magic prefix.
pub const SAB_MAGIC_ASM8: &[u8; 15] = b"ASM BinaryFile8";

// Real ACIS / ASM SAB v2 binary tag opcodes (verified against synthetic & binary streams):
pub const TAG_CHAR: u8 = 0x02;
pub const TAG_SHORT: u8 = 0x03;
pub const TAG_LONG: u8 = 0x04;
pub const TAG_FLOAT: u8 = 0x05;
pub const TAG_DOUBLE: u8 = 0x06;
pub const TAG_UTF8_U8: u8 = 0x07;
pub const TAG_UTF8_U16: u8 = 0x08;
pub const TAG_UTF8_U32: u8 = 0x09;
pub const TAG_TRUE: u8 = 0x0A;
pub const TAG_FALSE: u8 = 0x0B;
pub const TAG_POINTER: u8 = 0x0C;
pub const TAG_IDENT: u8 = 0x0D;
pub const TAG_SUBTYPE_IDENT: u8 = 0x0E;
pub const TAG_SUBTYPE_OPEN: u8 = 0x0F;
pub const TAG_SUBTYPE_CLOSE: u8 = 0x10;
pub const TAG_RECORD_END: u8 = 0x11;
pub const TAG_POSITION: u8 = 0x13;
pub const TAG_VECTOR_3D: u8 = 0x14;
pub const TAG_ENUM_LONG: u8 = 0x15;
pub const TAG_INT64: u8 = 0x17;

/// Returns `true` if `bytes` begins with `ACIS BinaryFile` or `ASM BinaryFile` (including `4`/`8`).
pub fn is_sab_bytes(bytes: &[u8]) -> bool {
    bytes.starts_with(SAB_MAGIC_ACIS) || bytes.starts_with(SAB_MAGIC_ASM)
}

struct BinReader<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> BinReader<'a> {
    fn new(bytes: &'a [u8], pos: usize) -> Self {
        Self { bytes, pos }
    }

    fn remaining(&self) -> usize {
        self.bytes.len().saturating_sub(self.pos)
    }

    fn peek_u8(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn read_u8(&mut self) -> Result<u8, SolidError> {
        let b = *self
            .bytes
            .get(self.pos)
            .ok_or_else(|| SolidError::BinaryDecode {
                byte_offset: self.pos,
                message: "unexpected EOF reading byte".to_string(),
            })?;
        self.pos += 1;
        Ok(b)
    }

    fn read_exact(&mut self, len: usize) -> Result<&'a [u8], SolidError> {
        if self.pos + len > self.bytes.len() {
            return Err(SolidError::BinaryDecode {
                byte_offset: self.pos,
                message: format!("unexpected EOF reading {len} bytes"),
            });
        }
        let slice = &self.bytes[self.pos..self.pos + len];
        self.pos += len;
        Ok(slice)
    }

    fn read_i16_le(&mut self) -> Result<i16, SolidError> {
        let b = self.read_exact(2)?;
        Ok(i16::from_le_bytes([b[0], b[1]]))
    }

    fn read_u16_le(&mut self) -> Result<u16, SolidError> {
        let b = self.read_exact(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    fn read_i32_le(&mut self) -> Result<i32, SolidError> {
        let b = self.read_exact(4)?;
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn read_u32_le(&mut self) -> Result<u32, SolidError> {
        let b = self.read_exact(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn read_i64_le(&mut self) -> Result<i64, SolidError> {
        let b = self.read_exact(8)?;
        Ok(i64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }

    fn read_f32_le(&mut self) -> Result<f32, SolidError> {
        let b = self.read_exact(4)?;
        Ok(f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn read_f64_le(&mut self) -> Result<f64, SolidError> {
        let b = self.read_exact(8)?;
        Ok(f64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }

    fn read_str_u8(&mut self) -> Result<String, SolidError> {
        let len = self.read_u8()? as usize;
        let b = self.read_exact(len)?;
        Ok(String::from_utf8_lossy(b).into_owned())
    }

    fn read_str_u16(&mut self) -> Result<String, SolidError> {
        let len = self.read_u16_le()? as usize;
        let b = self.read_exact(len)?;
        Ok(String::from_utf8_lossy(b).into_owned())
    }

    fn read_str_u32(&mut self) -> Result<String, SolidError> {
        let len = self.read_u32_le()? as usize;
        if len > self.remaining() {
            return Err(SolidError::BinaryDecode {
                byte_offset: self.pos,
                message: format!("string length {len} exceeds remaining SAB bytes"),
            });
        }
        let b = self.read_exact(len)?;
        Ok(String::from_utf8_lossy(b).into_owned())
    }

    fn read_tagged_string(&mut self) -> Result<String, SolidError> {
        let offset = self.pos;
        let tag = self.read_u8()?;
        match tag {
            TAG_UTF8_U8 | TAG_IDENT | TAG_SUBTYPE_IDENT => self.read_str_u8(),
            TAG_UTF8_U16 => self.read_str_u16(),
            TAG_UTF8_U32 => self.read_str_u32(),
            other => Err(SolidError::BinaryDecode {
                byte_offset: offset,
                message: format!("expected string tag in SAB header, got 0x{other:02X}"),
            }),
        }
    }

    fn read_tagged_f64(&mut self) -> Result<f64, SolidError> {
        let offset = self.pos;
        let tag = self.read_u8()?;
        match tag {
            TAG_DOUBLE => self.read_f64_le(),
            TAG_FLOAT => Ok(self.read_f32_le()? as f64),
            TAG_LONG => Ok(self.read_i32_le()? as f64),
            other => Err(SolidError::BinaryDecode {
                byte_offset: offset,
                message: format!("expected numeric tag in SAB header, got 0x{other:02X}"),
            }),
        }
    }
}

/// Parses a binary SAB (v400–v23200+) or binary ASM (`ASM BinaryFile4` / `ASM BinaryFile8`)
/// solid stream into an `AcisDocument` and `FileReport`.
pub fn read_sab(bytes: &[u8]) -> Result<(AcisDocument, FileReport), SolidError> {
    let (is_asm, magic_len) = if bytes.starts_with(SAB_MAGIC_ACIS) {
        (false, SAB_MAGIC_ACIS.len())
    } else if bytes.starts_with(SAB_MAGIC_ASM4) || bytes.starts_with(SAB_MAGIC_ASM8) {
        (true, SAB_MAGIC_ASM4.len())
    } else if bytes.starts_with(SAB_MAGIC_ASM) {
        (true, SAB_MAGIC_ASM.len())
    } else {
        return Err(SolidError::BinaryDecode {
            byte_offset: 0,
            message: "missing 'ACIS BinaryFile' or 'ASM BinaryFile' magic signature".to_string(),
        });
    };

    let mut rdr = BinReader::new(bytes, magic_len);
    // Support trailing space padding after bare `ASM BinaryFile` (14 bytes -> 15 bytes)
    if is_asm && magic_len == SAB_MAGIC_ASM.len() && rdr.peek_u8() == Some(b' ') {
        let _ = rdr.read_u8()?;
    }

    // Header 4 x u32 little-endian: `version`, `num_records`, `num_entities`, `flags`
    let version = rdr.read_u32_le()?;
    let num_records = rdr.read_u32_le()? as usize;
    let num_entities = rdr.read_u32_le()? as usize;
    let flags = rdr.read_u32_le()?;

    // 3 tagged strings: product_id, acis_version, date
    let product_id = rdr.read_tagged_string()?;
    let acis_version = rdr.read_tagged_string()?;
    let date = rdr.read_tagged_string()?;

    // 3 tagged doubles: mm_per_unit, resabs, resnor
    let mm_per_unit = rdr.read_tagged_f64()?;
    let resabs = rdr.read_tagged_f64()?.abs();
    let resnor = rdr.read_tagged_f64()?.abs();

    let format = if is_asm || acis_version.starts_with("ASM") {
        StreamFormat::Asm
    } else {
        StreamFormat::Sab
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
    let mut doc = AcisDocument::new(header);
    let mut ctx = DecodeContext::new(version, true);

    while rdr.remaining() > 0 {
        let rec_offset = rdr.pos;
        let first_tag = rdr.read_u8()?;

        // End-of-stream NUL padding
        if first_tag == 0x00 {
            break;
        }

        // Optional explicit negative record index (`TAG_LONG < 0`) before record type identifier
        let (_explicit_id, type_tag) = if first_tag == TAG_LONG {
            let v = rdr.read_i32_le()?;
            let next_t = rdr.read_u8()?;
            (if v <= 0 { Some((-v) as usize) } else { None }, next_t)
        } else {
            (None, first_tag)
        };

        // Read record type name.
        // In ACIS/ASM SAB v2, `TAG_SUBTYPE_IDENT` (`0x0E`) encodes a subclass prefix segment
        // `(len: u8, bytes)`. One or more `0x0E` prefixes chain together with `-` and terminate
        // at `TAG_IDENT` (`0x0D`), e.g.:
        //   0x0E "plane" 0x0D "surface" -> "plane-surface"
        //   0x0E "ref_vt" 0x0E "eye" 0x0D "attrib" -> "ref_vt-eye-attrib"
        let type_name = match type_tag {
            TAG_SUBTYPE_IDENT => {
                let mut parts = vec![rdr.read_str_u8()?];
                loop {
                    let seg_off = rdr.pos;
                    let nt = rdr.read_u8()?;
                    match nt {
                        TAG_SUBTYPE_IDENT => parts.push(rdr.read_str_u8()?),
                        TAG_IDENT | TAG_UTF8_U8 => {
                            parts.push(rdr.read_str_u8()?);
                            break;
                        }
                        other => {
                            return Err(SolidError::BinaryDecode {
                                byte_offset: seg_off,
                                message: format!(
                                    "expected subtype/ident continuation tag (0x0D/0x0E), got 0x{other:02X}"
                                ),
                            });
                        }
                    }
                }
                parts.join("-")
            }
            TAG_IDENT | TAG_UTF8_U8 => rdr.read_str_u8()?,
            other => {
                return Err(SolidError::BinaryDecode {
                    byte_offset: rec_offset,
                    message: format!("unexpected record header tag 0x{other:02X}"),
                });
            }
        };

        if type_name.starts_with("End-of-ACIS-data")
            || type_name.starts_with("End-of-ASM-data")
            || type_name.starts_with("Begin-of-ACIS-history-data")
        {
            break;
        }

        // Read record payload tokens until `TAG_RECORD_END` (`0x11`).
        let mut tokens = Vec::new();
        let mut brace_depth = 0i32;
        loop {
            let tok_offset = rdr.pos;
            let tag = rdr.read_u8()?;
            match tag {
                TAG_RECORD_END if brace_depth == 0 => break,
                TAG_RECORD_END => {
                    while brace_depth > 0 {
                        tokens.push(RecordToken::BraceClose);
                        brace_depth -= 1;
                    }
                    break;
                }
                TAG_SUBTYPE_OPEN => {
                    brace_depth += 1;
                    tokens.push(RecordToken::BraceOpen);
                }
                TAG_SUBTYPE_CLOSE => {
                    brace_depth = (brace_depth - 1).max(0);
                    tokens.push(RecordToken::BraceClose);
                }
                TAG_CHAR => {
                    let c = rdr.read_u8()?;
                    tokens.push(RecordToken::Int(c as i64));
                }
                TAG_SHORT => {
                    let v = rdr.read_i16_le()?;
                    tokens.push(RecordToken::Int(v as i64));
                }
                TAG_LONG | TAG_ENUM_LONG => {
                    let v = rdr.read_i32_le()?;
                    tokens.push(RecordToken::Int(v as i64));
                }
                TAG_INT64 => {
                    let v = rdr.read_i64_le()?;
                    tokens.push(RecordToken::Int(v));
                }
                TAG_FLOAT => {
                    let v = rdr.read_f32_le()?;
                    tokens.push(RecordToken::Float(v as f64));
                }
                TAG_DOUBLE => {
                    let v = rdr.read_f64_le()?;
                    tokens.push(RecordToken::Float(v));
                }
                TAG_UTF8_U8 => {
                    let s = rdr.read_str_u8()?;
                    tokens.push(RecordToken::StringLit(s));
                }
                TAG_UTF8_U16 => {
                    let s = rdr.read_str_u16()?;
                    tokens.push(RecordToken::StringLit(s));
                }
                TAG_UTF8_U32 => {
                    let s = rdr.read_str_u32()?;
                    tokens.push(RecordToken::StringLit(s));
                }
                TAG_IDENT => {
                    let s = rdr.read_str_u8()?;
                    tokens.push(RecordToken::Ident(s));
                }
                TAG_SUBTYPE_IDENT => {
                    // Preserve subtype prefix segments cleanly as Idents
                    let s = rdr.read_str_u8()?;
                    tokens.push(RecordToken::Ident(s));
                }
                TAG_TRUE => {
                    tokens.push(RecordToken::Bool(true));
                }
                TAG_FALSE => {
                    tokens.push(RecordToken::Bool(false));
                }
                TAG_POINTER => {
                    let p = rdr.read_i32_le()?;
                    tokens.push(RecordToken::Pointer(p as i64));
                }
                TAG_POSITION => {
                    let x = rdr.read_f64_le()?;
                    let y = rdr.read_f64_le()?;
                    let z = rdr.read_f64_le()?;
                    tokens.push(RecordToken::Position([x, y, z]));
                }
                TAG_VECTOR_3D => {
                    let x = rdr.read_f64_le()?;
                    let y = rdr.read_f64_le()?;
                    let z = rdr.read_f64_le()?;
                    tokens.push(RecordToken::Vector([x, y, z]));
                }
                other => {
                    return Err(SolidError::BinaryDecode {
                        byte_offset: tok_offset,
                        message: format!(
                            "unknown SAB token tag 0x{other:02X} inside '{type_name}'"
                        ),
                    });
                }
            }
        }

        let id = doc.records.len();
        let rec = decode_entity_record_with_ctx(id, &type_name, &tokens, &mut ctx, &mut report)?;
        doc.records.push(rec);
    }

    Ok((doc, report))
}
