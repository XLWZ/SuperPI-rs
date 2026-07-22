use super::DgtInt;

mod load;
mod add;
mod imul;
mod mul;
mod inv;
mod io;

pub struct DgtIntBuffer {
    sign: i8,
    exp: i32,
    digits: Box<[DgtInt]>,
}

impl DgtIntBuffer {
    pub fn new(size: usize) -> Self {
        Self {
            sign: 0,
            exp: 0,
            digits: vec![0 as DgtInt; size].into_boxed_slice(),
        }
    }

    pub fn sign(&self) -> i8 {
        self.sign
    }

    pub fn exp(&self) -> i32 {
        self.exp
    }
}

pub use mul::mul_radix_test;