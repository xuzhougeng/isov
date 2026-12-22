#!/bin/sh
# 生成 dist/iSOV.app、dist/isov 和安装镜像 dist/iSOV-<版本>-macos-<架构>.dmg。
#
# 默认是本机临时签名。要发给别人而不出现安全提示，需要 Apple 开发者账号：
#   SIGN_IDENTITY="Developer ID Application: ..."  签名证书
#   NOTARY_PROFILE=名称                            xcrun notarytool store-credentials 保存的凭据
set -eu
cd "$(dirname "$0")/.."
version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
app="dist/iSOV.app"
export MACOSX_DEPLOYMENT_TARGET=12.0

# 两种架构的编译目标都装了就做成通用程序，否则只做本机架构。
sysroot=$(rustc --print sysroot)
targets=""
for t in aarch64-apple-darwin x86_64-apple-darwin; do
  [ -d "$sysroot/lib/rustlib/$t/lib" ] && targets="$targets $t"
done
set -- $targets
for t in "$@"; do cargo build --release --target "$t" -p isov-viewer -p isov-cli; done
[ $# -gt 1 ] && arch=universal || arch=$(uname -m)

command rm -rf "$app"
mkdir -p "$app/Contents/MacOS"
join() { # 名称 输出
  inputs=""
  for t in $targets; do inputs="$inputs target/$t/release/$1"; done
  lipo -create $inputs -output "$2"
}
join isov-viewer "$app/Contents/MacOS/isov-viewer"
join isov dist/isov
cat > "$app/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>iSOV</string>
  <key>CFBundleIdentifier</key><string>org.isov.viewer</string>
  <key>CFBundleExecutable</key><string>isov-viewer</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleShortVersionString</key><string>$version</string>
  <key>CFBundleVersion</key><string>$version</string>
  <key>LSMinimumSystemVersion</key><string>$MACOSX_DEPLOYMENT_TARGET</string>
  <key>NSHighResolutionCapable</key><true/>
  <key>CFBundleDevelopmentRegion</key><string>en</string>
  <key>CFBundleLocalizations</key><array><string>en</string><string>zh-Hans</string></array>
</dict></plist>
PLIST
identity=${SIGN_IDENTITY:--}
if [ "$identity" = - ]; then
  codesign --force --sign - "$app"
  codesign --force --sign - dist/isov
else
  codesign --force --options runtime --timestamp --sign "$identity" "$app"
  codesign --force --options runtime --timestamp --sign "$identity" dist/isov
fi

dmg="dist/iSOV-$version-macos-$arch.dmg"
stage=$(mktemp -d)
cp -R "$app" "$stage/"
cp LICENSE "$stage/LICENSE.txt"
ln -s /Applications "$stage/Applications"
hdiutil create -quiet -ov -fs HFS+ -format UDZO -volname "iSOV" -srcfolder "$stage" "$dmg"
command rm -rf "$stage"
if [ -n "${NOTARY_PROFILE:-}" ]; then
  xcrun notarytool submit "$dmg" --keychain-profile "$NOTARY_PROFILE" --wait
  xcrun stapler staple "$dmg"
fi
echo "$dmg"
