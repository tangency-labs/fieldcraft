//! Expressions of the coordinates x, y, z: a value that varies over the model, such as a
//! temperature field (`sqrt(x^2 + y^2) + z`).
//!
//! The grammar is the usual one of arithmetic (precedence climbing, as in N. Wirth, *Compiler
//! Construction*, Addison-Wesley 1996, ch. 2–5, and the grammar of the C language's expressions,
//! ISO/IEC 9899, §6.5):
//!
//! ```text
//! expression = term { ("+" | "-") term }
//! term       = unary { ("*" | "/") unary }
//! unary      = ("-" | "+") unary | power
//! power      = atom [ "^" unary ]            (right-associative: 2^3^2 = 2^9; -x^2 = -(x^2))
//! atom       = number | "x" | "y" | "z" | "pi" | name "(" expression { "," expression } ")"
//!            | "(" expression ")"
//! ```
//!
//! Functions: `sqrt abs exp ln log10 sin cos tan asin acos atan` (one argument), `atan2 min max
//! pow` (two). Angles are radians. Transcendental functions come from `libm`, so a value is the
//! same bit for bit on every platform.
//!
//! The text is input-derived, so it is hostile: its length, nesting depth and size are capped,
//! a parse error names the position, and evaluation refuses a value that is not finite (a
//! negative square root, a division by zero) instead of passing it on.

use crate::{Error, Result};

/// The longest expression text, in bytes.
pub const MAX_EXPRESSION_LEN: usize = 1000;
/// The deepest recursion of the parser: each parenthesis or call costs four levels, each sign
/// one, so this allows about 60 nested parentheses.
pub const MAX_EXPRESSION_DEPTH: usize = 256;
/// The most nodes (numbers, variables, operators, calls) an expression may have.
pub const MAX_EXPRESSION_NODES: usize = 1000;

/// A parsed expression of x, y, z.
#[derive(Debug, Clone, PartialEq)]
pub struct Expression {
    /// The nodes in postfix order: evaluating them in turn on a stack gives the value.
    code: Vec<Op>,
    /// The deepest the stack gets while evaluating `code`.
    depth: usize,
}

/// Expressions whose stack stays this shallow evaluate without allocating.
const INLINE_STACK: usize = 32;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Op {
    Number(f64),
    /// x, y or z.
    Var(Axis),
    Neg,
    /// A function of one value.
    Call1(Fn1),
    /// An operator or a function of two values.
    Call2(Fn2),
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Axis {
    X,
    Y,
    Z,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Fn1 {
    Sqrt,
    Abs,
    Exp,
    Ln,
    Log10,
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Fn2 {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Atan2,
    Min,
    Max,
}

impl Fn1 {
    fn named(name: &str) -> Option<Fn1> {
        Some(match name {
            "sqrt" => Fn1::Sqrt,
            "abs" => Fn1::Abs,
            "exp" => Fn1::Exp,
            "ln" => Fn1::Ln,
            "log10" => Fn1::Log10,
            "sin" => Fn1::Sin,
            "cos" => Fn1::Cos,
            "tan" => Fn1::Tan,
            "asin" => Fn1::Asin,
            "acos" => Fn1::Acos,
            "atan" => Fn1::Atan,
            _ => return None,
        })
    }

    fn apply(self, a: f64) -> f64 {
        match self {
            Fn1::Sqrt => a.sqrt(),
            Fn1::Abs => a.abs(),
            Fn1::Exp => libm::exp(a),
            Fn1::Ln => libm::log(a),
            Fn1::Log10 => libm::log10(a),
            Fn1::Sin => libm::sin(a),
            Fn1::Cos => libm::cos(a),
            Fn1::Tan => libm::tan(a),
            Fn1::Asin => libm::asin(a),
            Fn1::Acos => libm::acos(a),
            Fn1::Atan => libm::atan(a),
        }
    }
}

impl Fn2 {
    fn named(name: &str) -> Option<Fn2> {
        Some(match name {
            "atan2" => Fn2::Atan2,
            "min" => Fn2::Min,
            "max" => Fn2::Max,
            "pow" => Fn2::Pow,
            _ => return None,
        })
    }

    fn apply(self, a: f64, b: f64) -> f64 {
        match self {
            Fn2::Add => a + b,
            Fn2::Sub => a - b,
            Fn2::Mul => a * b,
            Fn2::Div => a / b,
            Fn2::Pow => power(a, b),
            Fn2::Atan2 => libm::atan2(a, b),
            Fn2::Min => a.min(b),
            Fn2::Max => a.max(b),
        }
    }
}

/// `a` to the power `b`: by repeated multiplication for a small whole exponent (exact where
/// it can be, and defined for a negative base), else `libm::pow`.
fn power(a: f64, b: f64) -> f64 {
    if b == b.trunc() && b.abs() <= 64.0 {
        // In range and whole, so the cast is exact.
        let n = b.abs() as u32;
        let mut r = 1.0;
        for _ in 0..n {
            r *= a;
        }
        if b < 0.0 { 1.0 / r } else { r }
    } else {
        libm::pow(a, b)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Token<'a> {
    Number(f64),
    Name(&'a str),
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    Open,
    Close,
    Comma,
    End,
}

/// Splits the text into tokens, each with its byte position.
fn tokens(text: &str) -> Result<Vec<(usize, Token<'_>)>> {
    let bytes = text.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while let Some(&c) = bytes.get(i) {
        let start = i;
        let token = match c {
            b' ' | b'\t' | b'\n' | b'\r' => {
                i += 1;
                continue;
            }
            b'+' => Token::Plus,
            b'-' => Token::Minus,
            b'*' => Token::Star,
            b'/' => Token::Slash,
            b'^' => Token::Caret,
            b'(' => Token::Open,
            b')' => Token::Close,
            b',' => Token::Comma,
            b'0'..=b'9' | b'.' => {
                while bytes.get(i).is_some_and(|b| b.is_ascii_digit() || *b == b'.') {
                    i += 1;
                }
                // An exponent: e or E, an optional sign, digits.
                if bytes.get(i).is_some_and(|b| *b == b'e' || *b == b'E') {
                    let mut j = i + 1;
                    if bytes.get(j).is_some_and(|b| *b == b'+' || *b == b'-') {
                        j += 1;
                    }
                    if bytes.get(j).is_some_and(u8::is_ascii_digit) {
                        i = j;
                        while bytes.get(i).is_some_and(u8::is_ascii_digit) {
                            i += 1;
                        }
                    }
                }
                let s = text.get(start..i).unwrap_or_default();
                let v: f64 = s.parse().map_err(|_| syntax(start, &format!("`{s}` is not a number")))?;
                if !v.is_finite() {
                    return Err(syntax(start, &format!("`{s}` is not a finite number")));
                }
                out.push((start, Token::Number(v)));
                continue;
            }
            c if c.is_ascii_alphabetic() || c == b'_' => {
                while bytes.get(i).is_some_and(|b| b.is_ascii_alphanumeric() || *b == b'_') {
                    i += 1;
                }
                out.push((start, Token::Name(text.get(start..i).unwrap_or_default())));
                continue;
            }
            _ => {
                let ch = text.get(start..).and_then(|s| s.chars().next()).unwrap_or('?');
                return Err(syntax(
                    start,
                    &format!("`{ch}` is not part of an expression (use + - * / ^, parentheses, numbers, x, y, z and functions)"),
                ));
            }
        };
        out.push((start, token));
        i += 1;
    }
    out.push((text.len(), Token::End));
    Ok(out)
}

fn syntax(at: usize, what: &str) -> Error {
    Error::Invalid(format!("expression, at character {}: {what}", at + 1))
}

struct Parser<'a> {
    tokens: Vec<(usize, Token<'a>)>,
    next: usize,
    code: Vec<Op>,
}

impl<'a> Parser<'a> {
    fn peek(&self) -> (usize, Token<'a>) {
        self.tokens.get(self.next).copied().unwrap_or((0, Token::End))
    }

    fn bump(&mut self) -> (usize, Token<'a>) {
        let t = self.peek();
        self.next += 1;
        t
    }

    fn emit(&mut self, op: Op) -> Result<()> {
        if self.code.len() >= MAX_EXPRESSION_NODES {
            return Err(Error::Limit(format!("an expression has at most {MAX_EXPRESSION_NODES} numbers, variables and operations")));
        }
        self.code.push(op);
        Ok(())
    }

    fn deeper(depth: usize) -> Result<usize> {
        if depth >= MAX_EXPRESSION_DEPTH {
            return Err(Error::Limit("the expression nests too deep (about 60 parentheses or calls at most)".to_string()));
        }
        Ok(depth + 1)
    }

    fn expression(&mut self, depth: usize) -> Result<()> {
        let depth = Self::deeper(depth)?;
        self.term(depth)?;
        loop {
            let op = match self.peek().1 {
                Token::Plus => Op::Call2(Fn2::Add),
                Token::Minus => Op::Call2(Fn2::Sub),
                _ => return Ok(()),
            };
            self.bump();
            self.term(depth)?;
            self.emit(op)?;
        }
    }

    fn term(&mut self, depth: usize) -> Result<()> {
        let depth = Self::deeper(depth)?;
        self.unary(depth)?;
        loop {
            let op = match self.peek().1 {
                Token::Star => Op::Call2(Fn2::Mul),
                Token::Slash => Op::Call2(Fn2::Div),
                _ => return Ok(()),
            };
            self.bump();
            self.unary(depth)?;
            self.emit(op)?;
        }
    }

    fn unary(&mut self, depth: usize) -> Result<()> {
        let depth = Self::deeper(depth)?;
        match self.peek().1 {
            Token::Minus => {
                self.bump();
                self.unary(depth)?;
                self.emit(Op::Neg)
            }
            Token::Plus => {
                self.bump();
                self.unary(depth)
            }
            _ => self.power(depth),
        }
    }

    fn power(&mut self, depth: usize) -> Result<()> {
        let depth = Self::deeper(depth)?;
        self.atom(depth)?;
        if self.peek().1 == Token::Caret {
            self.bump();
            self.unary(depth)?;
            self.emit(Op::Call2(Fn2::Pow))?;
        }
        Ok(())
    }

    fn atom(&mut self, depth: usize) -> Result<()> {
        let (at, token) = self.bump();
        match token {
            Token::Number(v) => self.emit(Op::Number(v)),
            Token::Open => {
                self.expression(depth)?;
                self.expect_close()
            }
            Token::Name(name) => {
                if self.peek().1 == Token::Open {
                    self.bump();
                    return self.call(at, name, depth);
                }
                match name {
                    "x" => self.emit(Op::Var(Axis::X)),
                    "y" => self.emit(Op::Var(Axis::Y)),
                    "z" => self.emit(Op::Var(Axis::Z)),
                    "pi" => self.emit(Op::Number(std::f64::consts::PI)),
                    _ if Fn1::named(name).is_some() || Fn2::named(name).is_some() => {
                        Err(syntax(at, &format!("`{name}` is a function: write `{name}(…)`")))
                    }
                    _ => Err(syntax(at, &format!("unknown name `{name}` (the variables are x, y and z; the constant pi)"))),
                }
            }
            Token::End => Err(syntax(at, "the expression ends where a value is needed")),
            _ => Err(syntax(at, "a number, a variable, a function or `(` is needed here")),
        }
    }

    fn call(&mut self, at: usize, name: &str, depth: usize) -> Result<()> {
        let mut args = 0usize;
        loop {
            self.expression(depth)?;
            args += 1;
            match self.peek().1 {
                Token::Comma => {
                    self.bump();
                }
                _ => break,
            }
        }
        self.expect_close()?;
        match (Fn1::named(name), Fn2::named(name), args) {
            (Some(f), _, 1) => self.emit(Op::Call1(f)),
            (_, Some(f), 2) => self.emit(Op::Call2(f)),
            (Some(_), _, n) => Err(syntax(at, &format!("`{name}` takes one argument, not {n}"))),
            (_, Some(_), n) => Err(syntax(at, &format!("`{name}` takes two arguments, not {n}"))),
            _ => Err(syntax(
                at,
                &format!("unknown function `{name}` (sqrt, abs, exp, ln, log10, sin, cos, tan, asin, acos, atan, atan2, min, max, pow)"),
            )),
        }
    }

    fn expect_close(&mut self) -> Result<()> {
        match self.bump() {
            (_, Token::Close) => Ok(()),
            (at, _) => Err(syntax(at, "`)` is missing")),
        }
    }
}

impl Expression {
    /// Parses `text`, refusing a syntax error (naming where), an unknown name, and text longer,
    /// deeper or larger than the caps.
    pub fn parse(text: &str) -> Result<Expression> {
        if text.len() > MAX_EXPRESSION_LEN {
            return Err(Error::Limit(format!("an expression is at most {MAX_EXPRESSION_LEN} characters long")));
        }
        if text.trim().is_empty() {
            return Err(Error::Invalid("the expression is empty".into()));
        }
        let mut p = Parser { tokens: tokens(text)?, next: 0, code: Vec::new() };
        p.expression(0)?;
        match p.peek() {
            (_, Token::End) => {
                // Numbers and variables push, operators of two values pop one.
                let (mut height, mut depth) = (0usize, 0usize);
                for op in &p.code {
                    match op {
                        Op::Number(_) | Op::Var(_) => height += 1,
                        Op::Call2(_) => height = height.saturating_sub(1),
                        Op::Neg | Op::Call1(_) => {}
                    }
                    depth = depth.max(height);
                }
                Ok(Expression { code: p.code, depth })
            }
            (at, Token::Close) => Err(syntax(at, "`)` without its `(`")),
            (at, _) => Err(syntax(at, "an operator (+ - * / ^) is needed here")),
        }
    }

    /// The value at `(x, y, z)`; an error when it, or a value on the way, is not finite.
    pub fn evaluate(&self, xyz: [f64; 3]) -> Result<f64> {
        if self.depth <= INLINE_STACK { self.run(xyz, &mut [0.0; INLINE_STACK]) } else { self.run(xyz, &mut vec![0.0; self.depth]) }
    }

    /// Evaluates on `stack`, at least [`Expression::depth`] long.
    fn run(&self, [x, y, z]: [f64; 3], stack: &mut [f64]) -> Result<f64> {
        let malformed = || Error::Invalid("expression: malformed".into());
        let mut height = 0usize;
        for op in &self.code {
            let v = match *op {
                Op::Number(v) => v,
                Op::Var(Axis::X) => x,
                Op::Var(Axis::Y) => y,
                Op::Var(Axis::Z) => z,
                Op::Neg | Op::Call1(_) => {
                    height = height.checked_sub(1).ok_or_else(malformed)?;
                    let a = *stack.get(height).ok_or_else(malformed)?;
                    if let Op::Call1(f) = *op { f.apply(a) } else { -a }
                }
                Op::Call2(f) => {
                    height = height.checked_sub(2).ok_or_else(malformed)?;
                    let a = *stack.get(height).ok_or_else(malformed)?;
                    let b = *stack.get(height + 1).ok_or_else(malformed)?;
                    f.apply(a, b)
                }
            };
            if !v.is_finite() {
                return Err(Error::Invalid(format!(
                    "the expression has no finite value at ({x}, {y}, {z}) (a root of a negative number, a division by zero or an overflow)"
                )));
            }
            *stack.get_mut(height).ok_or_else(malformed)? = v;
            height += 1;
        }
        match (height, stack.first()) {
            (1, Some(v)) => Ok(*v),
            _ => Err(malformed()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(text: &str, xyz: [f64; 3]) -> f64 {
        Expression::parse(text).unwrap().evaluate(xyz).unwrap()
    }

    #[test]
    fn arithmetic_follows_the_usual_precedence() {
        assert_eq!(at("1 + 2 * 3", [0.0; 3]), 7.0);
        assert_eq!(at("(1 + 2) * 3", [0.0; 3]), 9.0);
        assert_eq!(at("8 / 4 / 2", [0.0; 3]), 1.0);
        assert_eq!(at("10 - 4 - 3", [0.0; 3]), 3.0);
        assert_eq!(at("2^3^2", [0.0; 3]), 512.0);
        assert_eq!(at("-x^2", [3.0, 0.0, 0.0]), -9.0);
        assert_eq!(at("2^-1", [0.0; 3]), 0.5);
        assert_eq!(at("--+-1", [0.0; 3]), -1.0);
        assert_eq!(at("1.5e3 + 2.5E-1 + .5", [0.0; 3]), 1500.75);
    }

    #[test]
    fn variables_functions_and_pi() {
        let r_plus_z = at("sqrt(x^2 + y^2) + z", [3.0, 4.0, 2.0]);
        assert_eq!(r_plus_z, 7.0);
        assert_eq!(at("min(x, y) + max(x, y) + abs(-z)", [1.0, 2.0, -3.0]), 6.0);
        assert_eq!(at("pow(x, 3)", [-2.0, 0.0, 0.0]), -8.0);
        assert!((at("sin(pi / 2) + cos(0) + atan2(1, 1)", [0.0; 3]) - (2.0 + std::f64::consts::FRAC_PI_4)).abs() < 1e-15);
        assert!((at("ln(exp(2)) + log10(1000)", [0.0; 3]) - 5.0).abs() < 1e-14);
        assert_eq!(at("(-2)^3", [0.0; 3]), -8.0);
    }

    #[test]
    fn errors_name_the_problem_and_never_panic() {
        for bad in
            ["", "   ", "1 +", "(1", "1)", "x y", "foo", "foo(1)", "sqrt", "sqrt(1, 2)", "min(1)", "1 $ 2", "é", "1..2", "x(1)", ",", "()", "1e999"]
        {
            assert!(Expression::parse(bad).is_err(), "{bad:?} parsed");
        }
        let e = Expression::parse("1 +").unwrap_err().to_string();
        assert!(e.contains("character 4"), "{e}");
        // Values that are not finite are refused where they arise.
        assert!(Expression::parse("sqrt(x)").unwrap().evaluate([-1.0, 0.0, 0.0]).is_err());
        assert!(Expression::parse("1 / x").unwrap().evaluate([0.0; 3]).is_err());
        assert!(Expression::parse("exp(x)").unwrap().evaluate([1000.0, 0.0, 0.0]).is_err());
        assert!(Expression::parse("x").unwrap().evaluate([f64::NAN, 0.0, 0.0]).is_err());
    }

    #[test]
    fn hostile_sizes_are_refused() {
        assert!(Expression::parse(&"1+".repeat(600)).is_err());
        assert!(Expression::parse(&format!("{}1{}", "(".repeat(200), ")".repeat(200))).is_err());
        assert!(Expression::parse(&"-".repeat(500)).is_err());
        assert!(Expression::parse(&format!("{}1", "-".repeat(MAX_EXPRESSION_DEPTH * 2))).is_err());
        // A stack deeper than the inline one evaluates on the heap.
        let deep = format!("{}1{}", "1 + (".repeat(40), ")".repeat(40));
        assert_eq!(at(&deep, [0.0; 3]), 41.0);
        // Within the caps it parses.
        assert!(Expression::parse(&format!("{}1{}", "(".repeat(10), ")".repeat(10))).is_ok());
        assert!(Expression::parse(&format!("{}x", "x+".repeat(400))).is_ok());
    }
}
