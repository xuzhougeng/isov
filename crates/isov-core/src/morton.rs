//! Z-order（Morton）编码。x 占偶数位，y 占奇数位。

fn spread(v: u32) -> u32 {
    let mut v = v & 0xFFFF;
    v = (v | v << 8) & 0x00FF_00FF;
    v = (v | v << 4) & 0x0F0F_0F0F;
    v = (v | v << 2) & 0x3333_3333;
    (v | v << 1) & 0x5555_5555
}

fn squash(v: u32) -> u32 {
    let mut v = v & 0x5555_5555;
    v = (v | v >> 1) & 0x3333_3333;
    v = (v | v >> 2) & 0x0F0F_0F0F;
    v = (v | v >> 4) & 0x00FF_00FF;
    (v | v >> 8) & 0x0000_FFFF
}

pub fn encode(x: u32, y: u32) -> u32 {
    debug_assert!(x <= 0xFFFF && y <= 0xFFFF);
    spread(x) | spread(y) << 1
}

pub fn decode(code: u32) -> (u32, u32) {
    (squash(code), squash(code >> 1))
}

/// 层级 `level` 的四叉树节点 `(x, y)` 覆盖的编码区间 `[start, end)`。
/// 用 u64 是因为最后一个节点的 `end` 会等于 2^32。
pub fn node_range(level: u32, x: u32, y: u32) -> (u64, u64) {
    let code = encode(x, y) as u64;
    (code << (2 * level), (code + 1) << (2 * level))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        for (x, y) in [(0, 0), (1, 0), (0, 1), (103, 77), (65535, 65535), (65535, 0)] {
            assert_eq!(decode(encode(x, y)), (x, y));
        }
    }

    #[test]
    fn node_range_covers_exactly_its_children() {
        for level in 0..4 {
            let (a, b) = node_range(level, 3, 5);
            let side = 1 << level;
            let mut inside = 0;
            for y in 0..64 {
                for x in 0..64 {
                    let c = encode(x, y) as u64;
                    let expect = x / side == 3 && y / side == 5;
                    assert_eq!((a..b).contains(&c), expect);
                    inside += expect as u32;
                }
            }
            assert_eq!(inside, side * side);
        }
    }
}
