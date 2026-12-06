//! Byte shuffle (`numcodecs.shuffle`): byte `j` of element `i` moves to `j * n + i`, so the
//! bytes of one significance sit together and compress. Inputs are whole elements: the codec
//! checks the length before it calls these.

/// The shuffled bytes of `bytes`, whole elements of `element` bytes. `element <= 1` is the identity.
pub fn shuffle(bytes: &[u8], element: usize) -> Vec<u8> {
    if element <= 1 {
        return bytes.to_vec();
    }
    let mut out = Vec::with_capacity(bytes.len());
    // Plane `j` is byte `j` of every element, written contiguously.
    for j in 0..element {
        out.extend(bytes.chunks_exact(element).filter_map(|e| e.get(j).copied()));
    }
    out
}

/// The inverse of [`shuffle`] for the same `element`.
pub fn unshuffle(bytes: &[u8], element: usize) -> Vec<u8> {
    let n = bytes.len() / element.max(1);
    if element <= 1 || n == 0 {
        return bytes.to_vec();
    }
    let planes: Vec<&[u8]> = bytes.chunks_exact(n).collect();
    let mut out = Vec::with_capacity(bytes.len());
    for i in 0..n {
        out.extend(planes.iter().filter_map(|plane| plane.get(i).copied()));
    }
    out
}
