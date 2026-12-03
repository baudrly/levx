//! Colour maps shared by the command-line renderer and the web app.

/// Name and evenly spaced RGB control points of every colour map; low values first.
pub const COLORMAPS: [(&str, &[u32]); 5] = [
    (
        "cyanotype",
        &[0x06162e, 0x0f2f5c, 0x1f5a94, 0x5f9fd0, 0xb9dcf0, 0xffffff],
    ),
    (
        "viridis",
        &[
            0x440154, 0x482878, 0x3e4a89, 0x31688e, 0x26828e, 0x1f9e89, 0x35b779, 0x6ece58,
            0xb5de2b, 0xfde725,
        ],
    ),
    (
        "magma",
        &[
            0x000004, 0x180f3d, 0x440f76, 0x721f81, 0x9e2f7f, 0xcd4071, 0xf1605d, 0xfd9668,
            0xfeca8d, 0xfcfdbf,
        ],
    ),
    (
        "inferno",
        &[
            0x000004, 0x1b0c41, 0x4a0c6b, 0x781c6d, 0xa52c60, 0xcf4446, 0xed6925, 0xfb9b06,
            0xf7d13d, 0xfcffa4,
        ],
    ),
    ("ink", &[0xffffff, 0xd9dee6, 0x8a94a6, 0x3d4658, 0x0b1220]),
];

/// 256-entry RGB lookup table of the named colour map.
pub fn lut(name: &str) -> Option<[[u8; 3]; 256]> {
    let stops = COLORMAPS.iter().find(|(n, _)| *n == name)?.1;
    let channels = |rgb: u32| [16, 8, 0].map(|shift| ((rgb >> shift) & 0xff) as f32);
    Some(std::array::from_fn(|i| {
        let at = i as f32 / 255.0 * (stops.len() - 1) as f32;
        let k = (at as usize).min(stops.len() - 2);
        let (lo, hi) = (channels(stops[k]), channels(stops[k + 1]));
        std::array::from_fn(|c| (lo[c] + (hi[c] - lo[c]) * (at - k as f32)).round() as u8)
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tables_hit_their_end_stops() {
        for (name, stops) in COLORMAPS {
            let table = lut(name).unwrap();
            let rgb = |c: [u8; 3]| u32::from_be_bytes([0, c[0], c[1], c[2]]);
            assert_eq!(rgb(table[0]), stops[0]);
            assert_eq!(rgb(table[255]), *stops.last().unwrap());
        }
        assert!(lut("nope").is_none());
    }
}
