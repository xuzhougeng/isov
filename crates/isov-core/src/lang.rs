//! 面向用户的文字只有中英两份，直接写在使用处。

use std::sync::atomic::{AtomicBool, Ordering};

static CHINESE: AtomicBool = AtomicBool::new(true);

pub fn set_chinese(on: bool) {
    CHINESE.store(on, Ordering::Relaxed);
}

pub fn is_chinese() -> bool {
    CHINESE.load(Ordering::Relaxed)
}

pub fn tr(zh: &'static str, en: &'static str) -> &'static str {
    if is_chinese() { zh } else { en }
}
