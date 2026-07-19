use syn::buffer::TokenBuffer;
use proc_macro2::TokenStream;
use std::str::FromStr;

use rayon::prelude::*;


fn main() {
    let res: i64 = (0..100000).into_par_iter().sum();
}