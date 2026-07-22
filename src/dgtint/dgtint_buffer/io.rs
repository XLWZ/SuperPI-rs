//! Rust port of the PI (π) calculation program originally written in C.
//!
//! This work is based on the original C implementation and subsequent
//! modifications by the following authors:
//!
//! - Original Copyright (C) 1999 Takuya OOURA <ooura@mmm.t.u-tokyo.ac.jp>
//! - Modifications Copyright (C) 2004, 2006 Dara Hazeghi <dhazeghi@yahoo.com>
//!
//! Rust port and additional changes Copyright (C) 2026 W.Z <xlwzforever@outlook.com>
//!
//! Permission is hereby granted, free of charge, to any person obtaining a copy
//! of this software and associated documentation files (the "Software"), to deal
//! in the Software without restriction, including without limitation the rights
//! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
//! copies of the Software, and to permit persons to whom the Software is
//! furnished to do so, subject to the following conditions:
//!
//! The above copyright notices and this permission notice shall be included in
//! all copies or substantial portions of the Software.
//!
//! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
//! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
//! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
//! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
//! SOFTWARE.

use super::DgtInt;
use super::DgtIntBuffer;

impl DgtIntBuffer {
    pub fn sprintf(
        &self,
        n: usize,
        log10_radix: i32,
        out: &mut [u8],
    ) -> Result<usize, std::io::Error> {
        let out_len = out.len();
        let mut buf = out;
        if self.sign < 0 {
            buf[0] = b'-';
            buf = &mut buf[1..];
        }

        let mut x = self.digits[0];
        let mut shift = log10_radix as usize;
        for k in (1..=shift).rev() {
            let y = (x % 10) as u8;
            x /= 10;
            buf[k] = b'0' + y;
            if y != 0 {
                shift = k;
            }
        }
        buf[0] = buf[shift];
        buf[1] = b'.';
        let mut outexp = log10_radix - shift as i32;
        if outexp > 0 {
            buf.copy_within((1 + shift)..=(shift + outexp as usize), 2);
        }
        buf = &mut buf[(2 + outexp as usize)..];
        for digit in self.digits[1..=(n - 1)].iter() {
            x = *digit;
            for ch in buf[0..log10_radix as usize].iter_mut().rev() {
                let y = (x % 10) as u8;
                x /= 10;
                *ch = b'0' + y;
            }
            buf = &mut buf[log10_radix as usize..];
        }
        buf[0] = b'e';
        buf = &mut buf[1..];
        outexp += log10_radix * self.exp;
        let exp_str = outexp.to_string();
        let exp_bytes = exp_str.as_bytes();
        let exp_len = exp_bytes.len();
        buf[..exp_len].copy_from_slice(exp_bytes);
        // Null-terminate for C-string compatibility
        if exp_len < buf.len() {
            buf[exp_len] = 0;
        }
        let total_len = out_len - buf.len() + exp_len;
        Ok(total_len)
    }

    pub fn sscanf(&mut self, n: usize, log10_radix: i32, input: &str) {
        let bytes = input.as_bytes();

        let rest = skip_spaces(bytes);

        let (sgn, rest) = match rest.first() {
            Some(b'-') => (-1, &rest[1..]),
            Some(b'+') => (1, &rest[1..]),
            _ => (1, rest),
        };
        self.sign = sgn;

        let rest = skip_zerospaces(rest);
        let outexp = parse_exp(rest);
        let (outexp, num_start) = adjust_exp_and_start(rest, outexp);

        let mut x = outexp / log10_radix;
        let mut outexp_mod = outexp - log10_radix * x;
        if outexp_mod < 0 {
            x -= 1;
            outexp_mod += log10_radix;
        }
        self.exp = x;
        let mut digit_idx = 0;
        x = 0;
        let mut rem = num_start;

        while digit_idx < n {
            let (next_rem, digit) = match rem.first() {
                None => break,
                Some(&b) => {
                    if matches!(b, b'.' | b' ') {
                        (&rem[1..], None)
                    } else if b.is_ascii_digit() {
                        (&rem[1..], Some(b - b'0'))
                    } else {
                        break;
                    }
                }
            };
            rem = next_rem;

            if let Some(d) = digit {
                x = 10 * x + d as i32;
                outexp_mod -= 1;
                if outexp_mod < 0 {
                    self.digits[digit_idx] = x as DgtInt;
                    digit_idx += 1;
                    x = 0;
                    outexp_mod = log10_radix - 1;
                }
            }
        }

        while outexp_mod >= 0 {
            x *= 10;
            outexp_mod -= 1;
        }

        if digit_idx < n {
            self.digits[digit_idx] = x as DgtInt;
            self.digits[digit_idx + 1..].fill(0);
        }

        if self.digits[0] == 0 {
            self.sign = 0;
            self.exp = 0;
        }
    }
}

#[inline]
fn skip_spaces(slice: &[u8]) -> &[u8] {
    match slice.iter().position(|&b| b != b' ') {
        Some(pos) => &slice[pos..],
        None => &[],
    }
}

#[inline]
fn skip_zerospaces(slice: &[u8]) -> &[u8] {
    match slice.iter().position(|&b| !matches!(b, b' ' | b'0')) {
        Some(pos) => &slice[pos..],
        None => &[],
    }
}

#[inline]
fn parse_exp(slice: &[u8]) -> i32 {
    if let Some(exp_pos) = slice
        .iter()
        .position(|&b| matches!(b, b'e' | b'E' | b'd' | b'D'))
    {
        let after = skip_spaces(&slice[exp_pos + 1..]);
        let num_len = after
            .iter()
            .position(|&c| !matches!(c, b'0'..=b'9' | b'-' | b'+'))
            .unwrap_or(after.len());
        let num_bytes = &after[..num_len];
        if let Ok(val) = str::from_utf8(num_bytes).unwrap_or("").parse() {
            return val;
        }
    }
    0
}

#[inline]
fn adjust_exp_and_start(mut slice: &[u8], mut outexp: i32) -> (i32, &[u8]) {
    if slice.first() == Some(&b'.') {
        loop {
            outexp -= 1;
            slice = skip_spaces(&slice[1..]);
            if slice.first() == Some(&b'0') && !slice.is_empty() {
                continue;
            }
            break;
        }
        (outexp, slice)
    } else if !slice.is_empty() {
        let mut scan = if slice.len() > 1 {
            skip_spaces(&slice[1..])
        } else {
            &[]
        };
        let mut digit_count = 0;
        while let Some(&b) = scan.first() {
            if b.is_ascii_digit() {
                digit_count += 1;
                scan = skip_spaces(&scan[1..]);
            } else {
                break;
            }
        }
        outexp += digit_count;
        (outexp, slice)
    } else {
        (outexp, slice)
    }
}
