#!/bin/sh
# 在 macOS 或 Linux 上生成 dist/iSOV-<版本>-windows-x64.zip。
# 需要 zig、python3，以及 rustup target add x86_64-pc-windows-gnu。
# 在 Windows 上直接 cargo build --release 即可，不需要这个脚本。
set -eu
cd "$(dirname "$0")/.."
root=$(pwd)
target=x86_64-pc-windows-gnu
version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
tools=target/zig-mingw
mkdir -p "$tools" dist
cp scripts/windows/zig-gcc.py "$tools/x86_64-w64-mingw32-gcc"
for t in dlltool ar; do printf '#!/bin/sh\nexec zig %s "$@"\n' $t > "$tools/x86_64-w64-mingw32-$t"; done
chmod +x "$tools"/*
PATH="$root/$tools:$PATH" CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER="$root/$tools/x86_64-w64-mingw32-gcc" \
  cargo build --release --target $target -p isov-viewer -p isov-cli
name="iSOV-$version-windows-x64"
stage=target/windows-package
mkdir -p "$stage/$name"
cp target/$target/release/isov-viewer.exe "$stage/$name/isov-viewer.exe"
cp target/$target/release/isov.exe "$stage/$name/isov.exe"
cp scripts/windows/README.txt "$stage/$name/README.txt"
cp LICENSE "$stage/$name/LICENSE.txt"
(cd "$stage" && python3 -m zipfile -c "$root/dist/$name.zip" "$name")
echo "dist/$name.zip"
