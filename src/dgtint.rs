pub mod dgtint_buffer;

pub type DgtInt = i16;
pub const DGT_INT_MAX: i32 = DgtInt::MAX as i32;

pub use dgtint_buffer::mul_radix_test;