use crate::error::SolidError;
use crate::math::{expand_acis_knots, AffineTransform3};
use crate::model::*;
use crate::report::{FileReport, ReportItem, ReportStatus};

struct Cursor<'a> {
    tokens: &'a [RecordToken],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn new(tokens: &'a [RecordToken]) -> Self {
        Self { tokens, pos: 0 }
    }

    fn peek(&self) -> Option<&'a RecordToken> {
        self.tokens.get(self.pos)
    }

    fn next(&mut self) -> Option<&'a RecordToken> {
        let tok = self.tokens.get(self.pos)?;
        self.pos += 1;
        Some(tok)
    }

    fn remaining(&self) -> &'a [RecordToken] {
        &self.tokens[self.pos..]
    }

    fn is_infinite_marker(tok: &RecordToken) -> bool {
        matches!(tok, RecordToken::Ident(s) if s == "I")
    }

    fn skip_infinite_markers(&mut self) {
        while let Some(tok) = self.peek() {
            if Self::is_infinite_marker(tok) {
                self.pos += 1;
            } else {
                break;
            }
        }
    }

    fn next_ptr(&mut self) -> Result<RecordRef, SolidError> {
        match self.next() {
            Some(RecordToken::Pointer(p)) => {
                if *p < 0 {
                    Ok(None)
                } else {
                    Ok(Some(*p as usize))
                }
            }
            Some(RecordToken::Int(p)) if *p == -1 => Ok(None),
            other => Err(SolidError::Parse {
                offset: self.pos,
                message: format!("expected entity pointer ($N), got {other:?}"),
            }),
        }
    }

    fn next_f64(&mut self) -> Result<f64, SolidError> {
        match self.next() {
            Some(RecordToken::Float(v)) => Ok(*v),
            Some(RecordToken::Int(v)) => Ok(*v as f64),
            other => Err(SolidError::Parse {
                offset: self.pos,
                message: format!("expected number, got {other:?}"),
            }),
        }
    }

    fn try_next_f64(&mut self) -> Option<f64> {
        match self.peek() {
            Some(RecordToken::Float(v)) => {
                let val = *v;
                self.pos += 1;
                Some(val)
            }
            Some(RecordToken::Int(v)) => {
                let val = *v as f64;
                self.pos += 1;
                Some(val)
            }
            _ => None,
        }
    }

    fn next_usize(&mut self) -> Result<usize, SolidError> {
        match self.next() {
            Some(RecordToken::Int(v)) if *v >= 0 => Ok(*v as usize),
            Some(RecordToken::Float(v)) if *v >= 0.0 && (*v - v.round()).abs() < 1e-9 => {
                Ok(v.round() as usize)
            }
            other => Err(SolidError::Parse {
                offset: self.pos,
                message: format!("expected non-negative integer, got {other:?}"),
            }),
        }
    }

    fn next_vec3(&mut self) -> Result<[f64; 3], SolidError> {
        if let Some(RecordToken::Position(v) | RecordToken::Vector(v)) = self.peek() {
            let out = *v;
            self.pos += 1;
            return Ok(out);
        }
        Ok([self.next_f64()?, self.next_f64()?, self.next_f64()?])
    }

    fn next_sense(&mut self) -> Result<Sense, SolidError> {
        match self.next() {
            Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => match s.as_str() {
                "forward" | "forward_v" | "F" => Ok(Sense::Forward),
                "reversed" | "reverse" | "reverse_v" | "R" => Ok(Sense::Reversed),
                _ => Err(SolidError::Parse {
                    offset: self.pos,
                    message: format!("expected sense (forward/reversed), got '{s}'"),
                }),
            },
            Some(RecordToken::Bool(b)) => Ok(if *b { Sense::Forward } else { Sense::Reversed }),
            other => Err(SolidError::Parse {
                offset: self.pos,
                message: format!("expected sense token, got {other:?}"),
            }),
        }
    }

    fn try_next_sense(&mut self) -> Option<Sense> {
        match self.peek() {
            Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => match s.as_str() {
                "forward" => {
                    self.pos += 1;
                    Some(Sense::Forward)
                }
                "reversed" | "reverse" => {
                    self.pos += 1;
                    Some(Sense::Reversed)
                }
                _ => None,
            },
            Some(RecordToken::Bool(b)) => {
                let val = *b;
                self.pos += 1;
                Some(if val { Sense::Forward } else { Sense::Reversed })
            }
            _ => None,
        }
    }

    fn next_sidedness(&mut self) -> Result<Sidedness, SolidError> {
        match self.next() {
            Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => match s.as_str() {
                "single" => Ok(Sidedness::Single),
                "double" => Ok(Sidedness::Double),
                _ => Ok(Sidedness::Single),
            },
            Some(RecordToken::Bool(b)) => Ok(if *b {
                Sidedness::Double
            } else {
                Sidedness::Single
            }),
            _ => Ok(Sidedness::Single),
        }
    }

    fn try_next_reverse_v(&mut self) -> bool {
        match self.peek() {
            Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => match s.as_str() {
                "reverse_v" | "reversed_v" | "reversed" => {
                    self.pos += 1;
                    true
                }
                "forward_v" | "forward" => {
                    self.pos += 1;
                    false
                }
                _ => false,
            },
            Some(RecordToken::Bool(b)) => {
                let val = *b;
                self.pos += 1;
                val
            }
            _ => false,
        }
    }

    fn try_next_param_range(&mut self) -> Option<[f64; 2]> {
        match self.peek() {
            Some(tok) if Self::is_infinite_marker(tok) => {
                self.skip_infinite_markers();
                None
            }
            Some(RecordToken::Float(_) | RecordToken::Int(_)) => {
                let save = self.pos;
                if let (Some(a), Some(b)) = (self.try_next_f64(), self.try_next_f64()) {
                    Some([a, b])
                } else {
                    self.pos = save;
                    None
                }
            }
            _ => None,
        }
    }
}

fn count_numeric_scalars(tokens: &[RecordToken]) -> usize {
    let mut count = 0;
    for t in tokens {
        match t {
            RecordToken::Float(_) | RecordToken::Int(_) => count += 1,
            RecordToken::Position(_) | RecordToken::Vector(_) => count += 3,
            _ => {}
        }
    }
    count
}

fn maybe_consume_v12_tag(
    cur: &mut Cursor<'_>,
    version: u32,
    expected_min_scalars: Option<usize>,
) -> Option<i64> {
    if version < 1200 {
        return None;
    }
    if let Some(RecordToken::Int(tag)) = cur.peek() {
        if let Some(min_scalars) = expected_min_scalars {
            // Only treat leading Int as v12 entity tag if there are more scalars than the geometry expects,
            // OR if the next token after it is a compact SAB Position/Vector.
            let after_is_compact = matches!(
                cur.tokens.get(cur.pos + 1),
                Some(RecordToken::Position(_) | RecordToken::Vector(_))
            );
            let total_scalars = count_numeric_scalars(cur.remaining());
            if after_is_compact || total_scalars > min_scalars {
                let val = *tag;
                cur.pos += 1;
                return Some(val);
            }
            return None;
        } else {
            let val = *tag;
            cur.pos += 1;
            return Some(val);
        }
    }
    None
}

fn parse_closure_token(cur: &mut Cursor<'_>) -> Option<ParamClosure> {
    match cur.peek() {
        Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => {
            let res = match s.as_str() {
                "open" => Some(ParamClosure::Open),
                "closed" => Some(ParamClosure::Closed),
                "periodic" => Some(ParamClosure::Periodic),
                _ => None,
            };
            if res.is_some() {
                cur.pos += 1;
            }
            res
        }
        _ => None,
    }
}

fn parse_rational_token(cur: &mut Cursor<'_>) -> Option<bool> {
    match cur.peek() {
        Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => {
            let res = match s.as_str() {
                "rational" => Some(true),
                "nonrational" | "non_rational" => Some(false),
                _ => None,
            };
            if res.is_some() {
                cur.pos += 1;
            }
            res
        }
        Some(RecordToken::Bool(b)) => {
            let val = *b;
            cur.pos += 1;
            Some(val)
        }
        _ => None,
    }
}

fn parse_singularity_token(cur: &mut Cursor<'_>) -> Option<PoleSingularity> {
    match cur.peek() {
        Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => {
            let res = match s.as_str() {
                "none" | "null" => Some(PoleSingularity::None),
                "low" | "u_low" | "v_low" => Some(PoleSingularity::Low),
                "high" | "u_high" | "v_high" => Some(PoleSingularity::High),
                "both" => Some(PoleSingularity::Both),
                _ => None,
            };
            if res.is_some() {
                cur.pos += 1;
            }
            res
        }
        _ => None,
    }
}

fn infer_ctrl_count(knot_mults: &[(f64, usize)], degree: usize) -> usize {
    let sum_m: usize = knot_mults.iter().map(|&(_, m)| m).sum();
    if knot_mults.len() >= 2 {
        let first_m = knot_mults[0].1;
        let last_m = knot_mults[knot_mults.len() - 1].1;
        if first_m > degree && last_m > degree && sum_m > degree + 1 {
            return sum_m - degree - 1;
        }
    }
    if sum_m + 1 > degree {
        sum_m + 1 - degree
    } else {
        degree + 1
    }
}

fn parse_flag_bool(tok: Option<&RecordToken>, true_word: &str) -> bool {
    match tok {
        Some(RecordToken::Bool(b)) => *b,
        Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => {
            s == true_word || s == "T" || s == "true"
        }
        Some(RecordToken::Int(v)) => *v != 0,
        _ => false,
    }
}

fn decode_spline_surface_inner(
    cur: &mut Cursor<'_>,
    sense: Sense,
) -> Result<SplineSurfaceData, SolidError> {
    if !matches!(cur.next(), Some(RecordToken::BraceOpen)) {
        return Err(SolidError::Parse {
            offset: cur.pos,
            message: "expected '{' at start of spline-surface definition".to_string(),
        });
    }
    let subtype = match cur.next() {
        Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => s.clone(),
        other => {
            return Err(SolidError::Parse {
                offset: cur.pos,
                message: format!("expected spline subtype name, got {other:?}"),
            })
        }
    };

    // Optional `full` / `nub`form specifier in v600/v700+
    if let Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) = cur.peek() {
        if matches!(s.as_str(), "full" | "nub" | "nurbs") {
            cur.pos += 1;
        }
    }

    let degree_u = cur.next_usize()?;
    let degree_v = cur.next_usize()?;

    let rational_u = parse_rational_token(cur).unwrap_or(false);
    let rational_v = parse_rational_token(cur).unwrap_or(rational_u);

    let closure_u = parse_closure_token(cur).unwrap_or(ParamClosure::Open);
    let closure_v = parse_closure_token(cur).unwrap_or(ParamClosure::Open);

    let singularity_u = parse_singularity_token(cur).unwrap_or(PoleSingularity::None);
    let singularity_v = parse_singularity_token(cur).unwrap_or(PoleSingularity::None);

    let num_knots_u = cur.next_usize()?;
    let mut knot_mults_u = Vec::with_capacity(num_knots_u);
    for _ in 0..num_knots_u {
        let kv = cur.next_f64()?;
        let km = cur.next_usize()?;
        knot_mults_u.push((kv, km));
    }

    let num_knots_v = cur.next_usize()?;
    let mut knot_mults_v = Vec::with_capacity(num_knots_v);
    for _ in 0..num_knots_v {
        let kv = cur.next_f64()?;
        let km = cur.next_usize()?;
        knot_mults_v.push((kv, km));
    }

    // Count remaining numeric scalars before matching `}` so we verify `(nu, nv)` accurately.
    let mut rem_scalars = 0usize;
    let mut brace_depth = 1i32;
    let mut scan = cur.pos;
    while scan < cur.tokens.len() && brace_depth > 0 {
        match &cur.tokens[scan] {
            RecordToken::BraceOpen => brace_depth += 1,
            RecordToken::BraceClose => brace_depth -= 1,
            RecordToken::Float(_) | RecordToken::Int(_) if brace_depth == 1 => rem_scalars += 1,
            RecordToken::Position(_) | RecordToken::Vector(_) if brace_depth == 1 => {
                rem_scalars += 3
            }
            _ => {}
        }
        scan += 1;
    }

    let has_weights = rational_u || rational_v;
    let stride = if has_weights { 4 } else { 3 };
    let mut nu = infer_ctrl_count(&knot_mults_u, degree_u);
    let mut nv = infer_ctrl_count(&knot_mults_v, degree_v);

    // Cross-check against remaining scalar count in case endpoint multiplicities used the alternate convention.
    if nu * nv * stride > rem_scalars {
        let sum_u: usize = knot_mults_u.iter().map(|&(_, m)| m).sum();
        let sum_v: usize = knot_mults_v.iter().map(|&(_, m)| m).sum();
        let alt_nu = sum_u.saturating_sub(degree_u + 1).max(degree_u + 1);
        let alt_nv = sum_v.saturating_sub(degree_v + 1).max(degree_v + 1);
        if alt_nu * alt_nv * stride <= rem_scalars {
            nu = alt_nu;
            nv = alt_nv;
        }
    }

    let mut poles = vec![vec![[0.0; 3]; nv]; nu];
    let mut weights = has_weights.then(|| vec![vec![1.0; nv]; nu]);

    for iv in 0..nv {
        for iu in 0..nu {
            poles[iu][iv] = cur.next_vec3()?;
            if let Some(ref mut ws) = weights {
                ws[iu][iv] = cur.next_f64()?;
            }
        }
    }

    let fit_tol = cur.try_next_f64().unwrap_or(0.0);

    // Advance to matching `}`
    let mut depth = 1i32;
    while depth > 0 {
        match cur.next() {
            Some(RecordToken::BraceOpen) => depth += 1,
            Some(RecordToken::BraceClose) => depth -= 1,
            None => break,
            _ => {}
        }
    }

    let knots_u = expand_acis_knots(&knot_mults_u, nu, degree_u);
    let knots_v = expand_acis_knots(&knot_mults_v, nv, degree_v);

    Ok(SplineSurfaceData {
        subtype,
        sense,
        degree_u,
        degree_v,
        rational_u,
        rational_v,
        closure_u,
        closure_v,
        singularity_u,
        singularity_v,
        knots_u,
        knots_v,
        knot_mults_u,
        knot_mults_v,
        poles,
        weights,
        fit_tol,
    })
}

fn decode_intcurve_inner(
    cur: &mut Cursor<'_>,
    sense: Sense,
) -> Result<IntcurveCurveData, SolidError> {
    if !matches!(cur.next(), Some(RecordToken::BraceOpen)) {
        return Err(SolidError::Parse {
            offset: cur.pos,
            message: "expected '{' at start of intcurve-curve definition".to_string(),
        });
    }
    let subtype = match cur.next() {
        Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => s.clone(),
        other => {
            return Err(SolidError::Parse {
                offset: cur.pos,
                message: format!("expected intcurve subtype, got {other:?}"),
            })
        }
    };

    if let Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) = cur.peek() {
        if matches!(s.as_str(), "full" | "nub" | "nurbs") {
            cur.pos += 1;
        }
    }

    let degree = cur.next_usize()?;
    let rational = parse_rational_token(cur).unwrap_or(false);
    let closure = parse_closure_token(cur).unwrap_or(ParamClosure::Open);

    // Optional singularity token in some ACIS versions
    let _ = parse_singularity_token(cur);

    let num_knots = cur.next_usize()?;
    let mut knot_mults = Vec::with_capacity(num_knots);
    for _ in 0..num_knots {
        let kv = cur.next_f64()?;
        let km = cur.next_usize()?;
        knot_mults.push((kv, km));
    }

    let n_ctrl = infer_ctrl_count(&knot_mults, degree);
    let mut poles = Vec::with_capacity(n_ctrl);
    let mut weights = rational.then(|| Vec::with_capacity(n_ctrl));

    for _ in 0..n_ctrl {
        poles.push(cur.next_vec3()?);
        if let Some(ref mut ws) = weights {
            ws.push(cur.next_f64()?);
        }
    }

    let mut surface1 = None;
    let mut surface2 = None;
    let mut fit_tol = 0.0;

    // Consume optional surface refs, embedded pcurves `{ ... }`, and fit tolerance until matching `}`
    let mut depth = 1i32;
    while depth > 0 {
        match cur.next() {
            Some(RecordToken::BraceOpen) => depth += 1,
            Some(RecordToken::BraceClose) => depth -= 1,
            Some(RecordToken::Pointer(p)) if depth == 1 => {
                let r = (*p >= 0).then_some(*p as usize);
                if surface1.is_none() {
                    surface1 = r;
                } else if surface2.is_none() {
                    surface2 = r;
                }
            }
            Some(RecordToken::Float(f)) if depth == 1 => {
                fit_tol = *f;
            }
            None => break,
            _ => {}
        }
    }

    let knots = expand_acis_knots(&knot_mults, n_ctrl, degree);

    Ok(IntcurveCurveData {
        subtype,
        sense,
        degree,
        rational,
        closure,
        knots,
        knot_mults,
        poles,
        weights,
        surface1,
        surface2,
        fit_tol,
    })
}

fn decode_pcurve_inner(cur: &mut Cursor<'_>) -> Result<PcurveData, SolidError> {
    let sense = cur.try_next_sense().unwrap_or(Sense::Forward);

    // Optional pcurve index or wrapper ident (`exppc`, `intpc`, `0`, `1`) before `{` or `$surface`
    while let Some(tok) = cur.peek() {
        match tok {
            RecordToken::BraceOpen | RecordToken::Pointer(_) => break,
            RecordToken::Ident(_) | RecordToken::Int(_) => {
                cur.pos += 1;
            }
            _ => break,
        }
    }

    if matches!(cur.peek(), Some(RecordToken::BraceOpen)) {
        cur.next(); // consume `{`
        let subtype = match cur.next() {
            Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) => s.clone(),
            _ => "exppc".to_string(),
        };
        if let Some(RecordToken::Ident(s) | RecordToken::StringLit(s)) = cur.peek() {
            if matches!(s.as_str(), "full" | "nub" | "nurbs") {
                cur.pos += 1;
            }
        }
        let degree = cur.next_usize()?;
        let rational = parse_rational_token(cur).unwrap_or(false);
        let closure = parse_closure_token(cur).unwrap_or(ParamClosure::Open);
        let _ = parse_singularity_token(cur);

        let num_knots = cur.next_usize()?;
        let mut knot_mults = Vec::with_capacity(num_knots);
        for _ in 0..num_knots {
            let kv = cur.next_f64()?;
            let km = cur.next_usize()?;
            knot_mults.push((kv, km));
        }

        let n_ctrl = infer_ctrl_count(&knot_mults, degree);
        let mut poles_uv = Vec::with_capacity(n_ctrl);
        let mut weights = rational.then(|| Vec::with_capacity(n_ctrl));

        for _ in 0..n_ctrl {
            let u = cur.next_f64()?;
            let v = cur.next_f64()?;
            poles_uv.push([u, v]);
            if let Some(ref mut ws) = weights {
                ws.push(cur.next_f64()?);
            }
        }

        let mut surface = None;
        let mut depth = 1i32;
        while depth > 0 {
            match cur.next() {
                Some(RecordToken::BraceOpen) => depth += 1,
                Some(RecordToken::BraceClose) => depth -= 1,
                Some(RecordToken::Pointer(p)) if depth == 1 && surface.is_none() => {
                    surface = (*p >= 0).then_some(*p as usize);
                }
                None => break,
                _ => {}
            }
        }

        if surface.is_none() {
            if let Some(RecordToken::Pointer(_)) = cur.peek() {
                surface = cur.next_ptr().ok().flatten();
            }
        }
        let du = cur.try_next_f64().unwrap_or(0.0);
        let dv = cur.try_next_f64().unwrap_or(0.0);
        let knots = expand_acis_knots(&knot_mults, n_ctrl, degree);

        Ok(PcurveData {
            subtype,
            sense,
            degree,
            rational,
            closure,
            knots,
            knot_mults,
            poles_uv,
            weights,
            surface,
            offset_uv: [du, dv],
        })
    } else {
        // Offset-reference pcurve (`$surface <du> <dv>`)
        let surface = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
            cur.next_ptr()?
        } else {
            None
        };
        let du = cur.try_next_f64().unwrap_or(0.0);
        let dv = cur.try_next_f64().unwrap_or(0.0);
        Ok(PcurveData {
            subtype: "ref_pcurve".to_string(),
            sense,
            degree: 0,
            rational: false,
            closure: ParamClosure::Open,
            knots: Vec::new(),
            knot_mults: Vec::new(),
            poles_uv: Vec::new(),
            weights: None,
            surface,
            offset_uv: [du, dv],
        })
    }
}

/// Decodes a single raw record `(id, type_name, tokens)` into an `EntityRecord` and records status in `FileReport`.
/// Unrecognized entity types (attributes, vendor extensions) or unrecognised procedural subtypes are retained
/// intact in `EntityKind::Unknown(UnknownRecord)` and reported as `kept_opaque`, never silently dropped.
pub fn decode_entity_record(
    id: usize,
    type_name: &str,
    tokens: &[RecordToken],
    version: u32,
    report: &mut FileReport,
) -> Result<EntityRecord, SolidError> {
    let mut cur = Cursor::new(tokens);
    let attrib = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
        cur.next_ptr()?
    } else {
        None
    };
    let post_attrib_pos = cur.pos;

    let try_typed = |cur: &mut Cursor<'_>| -> Result<(Option<i64>, EntityKind), SolidError> {
        match type_name {
            "body" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let lump = cur.next_ptr()?;
                let wire = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                let transform = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                Ok((
                    tag,
                    EntityKind::Body(BodyData {
                        lump,
                        wire,
                        transform,
                    }),
                ))
            }
            "lump" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let next_lump = cur.next_ptr()?;
                let shell = cur.next_ptr()?;
                let body = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                Ok((
                    tag,
                    EntityKind::Lump(LumpData {
                        next_lump,
                        shell,
                        body,
                    }),
                ))
            }
            "shell" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let next_shell = cur.next_ptr()?;
                let subshell = cur.next_ptr()?;
                let face = cur.next_ptr()?;
                // In ACIS v400 some shells omit `$wire` and have only 4 pointers (`$next $subshell $face $lump`).
                let p4 = cur.next_ptr()?;
                let (wire, lump) = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    (p4, cur.next_ptr()?)
                } else {
                    (None, p4)
                };
                Ok((
                    tag,
                    EntityKind::Shell(ShellData {
                        next_shell,
                        subshell,
                        face,
                        wire,
                        lump,
                    }),
                ))
            }
            "subshell" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let parent = cur.next_ptr()?;
                let next_subshell = cur.next_ptr()?;
                let child_subshell = cur.next_ptr()?;
                let face = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                Ok((
                    tag,
                    EntityKind::Subshell(SubshellData {
                        parent,
                        next_subshell,
                        child_subshell,
                        face,
                    }),
                ))
            }
            "face" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let next_face = cur.next_ptr()?;
                let loop_ref = cur.next_ptr()?;
                let shell = cur.next_ptr()?;
                // In v500+, `$subshell` sits between `$shell` and `$surface`; in very old v1.x–v3.x it may have 4 pointers.
                let p4 = cur.next_ptr()?;
                let (subshell, surface) = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    (p4, cur.next_ptr()?)
                } else {
                    (None, p4)
                };
                let sense = cur.next_sense()?;
                let sidedness = cur.next_sidedness()?;
                Ok((
                    tag,
                    EntityKind::Face(FaceData {
                        next_face,
                        loop_ref,
                        shell,
                        subshell,
                        surface,
                        sense,
                        sidedness,
                        stored_wireframe: Vec::new(),
                    }),
                ))
            }
            "wire" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let next_wire = cur.next_ptr()?;
                let coedge = cur.next_ptr()?;
                let owner = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                Ok((
                    tag,
                    EntityKind::Wire(WireData {
                        next_wire,
                        coedge,
                        owner,
                    }),
                ))
            }
            "loop" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let next_loop = cur.next_ptr()?;
                let coedge = cur.next_ptr()?;
                let face = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                Ok((
                    tag,
                    EntityKind::Loop(LoopData {
                        next_loop,
                        coedge,
                        face,
                    }),
                ))
            }
            "coedge" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let next_coedge = cur.next_ptr()?;
                let prev_coedge = cur.next_ptr()?;
                let partner_coedge = cur.next_ptr()?;
                let edge = cur.next_ptr()?;
                let sense = cur.next_sense()?;
                let owner_loop_or_wire = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                let pcurve = if matches!(cur.peek(), Some(RecordToken::Pointer(_))) {
                    cur.next_ptr()?
                } else {
                    None
                };
                Ok((
                    tag,
                    EntityKind::Coedge(CoedgeData {
                        next_coedge,
                        prev_coedge,
                        partner_coedge,
                        edge,
                        sense,
                        owner_loop_or_wire,
                        pcurve,
                    }),
                ))
            }
            "edge" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let start_vertex = cur.next_ptr()?;
                let start_param = cur.try_next_f64();
                let end_vertex = cur.next_ptr()?;
                let end_param = cur.try_next_f64();
                let coedge = cur.next_ptr()?;
                let curve = cur.next_ptr()?;
                let sense = cur.next_sense()?;
                Ok((
                    tag,
                    EntityKind::Edge(EdgeData {
                        start_vertex,
                        start_param,
                        end_vertex,
                        end_param,
                        coedge,
                        curve,
                        sense,
                    }),
                ))
            }
            "vertex" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let coedge_or_edge = cur.next_ptr()?;
                let point = cur.next_ptr()?;
                Ok((
                    tag,
                    EntityKind::Vertex(VertexData {
                        coedge_or_edge,
                        point,
                    }),
                ))
            }
            "transform" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(13));
                // ACIS transform stores 3 row vectors of R (for row-vector convention `p' = scale * (p * R_acis) + T`
                // OR 3 rows `[r00 r01 r02 r10 r11 r12 r20 r21 r22]`, `[tx ty tz]`, `scale`, `rotate`, `reflect`, `shear`).
                // We store `matrix[row][col]` such that `apply_point(p) = scale * (M * p) + T`, consistent between reader and writer.
                let r0 = cur.next_vec3()?;
                let r1 = cur.next_vec3()?;
                let r2 = cur.next_vec3()?;
                let translation = cur.next_vec3()?;
                let scale = cur.try_next_f64().unwrap_or(1.0);
                let rotate = parse_flag_bool(cur.next(), "rotate");
                let reflect = parse_flag_bool(cur.next(), "reflect");
                let shear = parse_flag_bool(cur.next(), "shear");
                Ok((
                    tag,
                    EntityKind::Transform(TransformData {
                        affine: AffineTransform3 {
                            matrix: [r0, r1, r2],
                            translation,
                            scale,
                            rotate,
                            reflect,
                            shear,
                        },
                    }),
                ))
            }
            "point" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(3));
                let coords = cur.next_vec3()?;
                Ok((tag, EntityKind::Point(PointData { coords })))
            }
            "straight-curve" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(8));
                let root = cur.next_vec3()?;
                let dir = cur.next_vec3()?;
                let param_range = cur.try_next_param_range();
                Ok((
                    tag,
                    EntityKind::StraightCurve(StraightCurveData {
                        root,
                        dir,
                        param_range,
                    }),
                ))
            }
            "ellipse-curve" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(12));
                let center = cur.next_vec3()?;
                let normal = cur.next_vec3()?;
                let major_axis = cur.next_vec3()?;
                let radius_ratio = cur.next_f64()?;
                let param_range = cur.try_next_param_range();
                Ok((
                    tag,
                    EntityKind::EllipseCurve(EllipseCurveData {
                        center,
                        normal,
                        major_axis,
                        radius_ratio,
                        param_range,
                    }),
                ))
            }
            "plane-surface" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(13));
                let root = cur.next_vec3()?;
                let normal = cur.next_vec3()?;
                let u_dir = cur.next_vec3()?;
                let reverse_v = cur.try_next_reverse_v();
                Ok((
                    tag,
                    EntityKind::PlaneSurface(PlaneSurfaceData {
                        root,
                        normal,
                        u_dir,
                        reverse_v,
                    }),
                ))
            }
            "cone-surface" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(13));
                let root = cur.next_vec3()?;
                let axis = cur.next_vec3()?;
                let major_axis = cur.next_vec3()?;
                let radius_ratio = cur.next_f64()?;
                cur.skip_infinite_markers();
                // Some versions store u-interval `[u0, u1]` or `I I` before `cos_angle sin_angle`
                let cos_angle = cur.next_f64()?;
                let sin_angle = cur.next_f64()?;
                let u_scale = cur.try_next_f64().unwrap_or(1.0);
                let reverse_v = cur.try_next_reverse_v();
                Ok((
                    tag,
                    EntityKind::ConeSurface(ConeSurfaceData {
                        root,
                        axis,
                        major_axis,
                        radius_ratio,
                        cos_angle,
                        sin_angle,
                        u_scale,
                        reverse_v,
                    }),
                ))
            }
            "sphere-surface" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(10));
                let center = cur.next_vec3()?;
                let radius = cur.next_f64()?;
                cur.skip_infinite_markers();
                let uv_oridir = cur.next_vec3()?;
                let pole_dir = cur.next_vec3()?;
                let reverse_v = cur.try_next_reverse_v();
                Ok((
                    tag,
                    EntityKind::SphereSurface(SphereSurfaceData {
                        center,
                        radius,
                        uv_oridir,
                        pole_dir,
                        reverse_v,
                    }),
                ))
            }
            "torus-surface" => {
                let tag = maybe_consume_v12_tag(cur, version, Some(11));
                let center = cur.next_vec3()?;
                let normal = cur.next_vec3()?;
                let major_radius = cur.next_f64()?;
                let minor_radius = cur.next_f64()?;
                cur.skip_infinite_markers();
                let uv_oridir = cur.next_vec3()?;
                let reverse_v = cur.try_next_reverse_v();
                Ok((
                    tag,
                    EntityKind::TorusSurface(TorusSurfaceData {
                        center,
                        normal,
                        major_radius,
                        minor_radius,
                        uv_oridir,
                        reverse_v,
                    }),
                ))
            }
            "spline-surface" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let sense = cur.try_next_sense().unwrap_or(Sense::Forward);
                let data = decode_spline_surface_inner(cur, sense)?;
                Ok((tag, EntityKind::SplineSurface(data)))
            }
            "intcurve-curve" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let sense = cur.try_next_sense().unwrap_or(Sense::Forward);
                let data = decode_intcurve_inner(cur, sense)?;
                Ok((tag, EntityKind::IntcurveCurve(data)))
            }
            "pcurve" => {
                let tag = maybe_consume_v12_tag(cur, version, None);
                let data = decode_pcurve_inner(cur)?;
                Ok((tag, EntityKind::Pcurve(data)))
            }
            _ => Err(SolidError::Parse {
                offset: cur.pos,
                message: format!("unrecognized record type '{type_name}'"),
            }),
        }
    };

    let known_type = matches!(
        type_name,
        "body"
            | "lump"
            | "shell"
            | "subshell"
            | "face"
            | "wire"
            | "loop"
            | "coedge"
            | "edge"
            | "vertex"
            | "transform"
            | "point"
            | "straight-curve"
            | "ellipse-curve"
            | "plane-surface"
            | "cone-surface"
            | "sphere-surface"
            | "torus-surface"
            | "spline-surface"
            | "intcurve-curve"
            | "pcurve"
    );

    match try_typed(&mut cur) {
        Ok((entity_tag, kind)) => {
            report.counts.understood += 1;
            Ok(EntityRecord {
                id,
                attrib,
                entity_tag,
                kind,
            })
        }
        Err(_) => {
            // Preserve unrecognized attributes, vendor entities, or unsupported procedural subtypes verbatim!
            report.counts.kept_opaque += 1;
            let (msg_he, msg_en) = if known_type {
                (
                    format!("תת־סוג מורכב ברשומה ${id} ({type_name}) נשמר כפי שהוא ללא אובדן"),
                    format!("Procedural subtype on record ${id} ({type_name}) preserved opaque without loss"),
                )
            } else {
                (
                    format!("רשומת תכונה או הרחבה ${id} ({type_name}) נשמרה כפי שהיא ללא שינוי"),
                    format!("Attribute or extension record ${id} ({type_name}) preserved intact"),
                )
            };
            report.items.push(ReportItem {
                status: ReportStatus::KeptOpaque,
                handle: format!("${id}"),
                entity_type: type_name.to_string(),
                sheet: None,
                message_he: msg_he,
                message_en: msg_en,
            });
            Ok(EntityRecord {
                id,
                attrib,
                entity_tag: None,
                kind: EntityKind::Unknown(UnknownRecord {
                    type_name: type_name.to_string(),
                    raw_tokens: tokens[post_attrib_pos..].to_vec(),
                }),
            })
        }
    }
}
