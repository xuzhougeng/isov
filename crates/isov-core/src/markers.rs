//! 基因名列表和标记组的写法，界面和命令行共用。

/// 拆开用逗号、分号、空白或换行分隔的基因名。
pub fn split_genes(text: &str) -> impl Iterator<Item = &str> {
    text.split([',', '，', '、', ';', '；', ' ', '\n', '\r', '\t']).filter(|s| !s.is_empty())
}

/// 标记组写作 `名称: 基因, 基因`，返回名称和后面的基因列表。没有冒号时不是标记组。
pub fn split_set(text: &str) -> Option<(&str, &str)> {
    let (name, genes) = text.split_once([':', '：'])?;
    Some((name.trim(), genes)).filter(|(name, _)| !name.is_empty())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sets() {
        let (name, genes) = split_set("小胶质细胞： Csf1r, Cx3cr1、Tmem119").unwrap();
        assert_eq!((name, split_genes(genes).collect::<Vec<_>>()), ("小胶质细胞", vec!["Csf1r", "Cx3cr1", "Tmem119"]));
        assert_eq!(split_set("CD3D, TRAC"), None);
        assert_eq!(split_set(": CD3D"), None);
    }
}
