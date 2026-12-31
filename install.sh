#!/bin/sh
# Installs the bloodmap program that lies beside this script.
#
# usage: ./install.sh [--prefix FOLDER] [--skill]
#
#   --prefix FOLDER    install FOLDER/bin/bloodmap [~/.local]
#   --skill            also install the skill for Claude Code, as `bloodmap skill --install` does
set -eu

prefix=${HOME:-}/.local
skill=no
while [ $# -gt 0 ]; do
	case $1 in
		--prefix) [ $# -gt 1 ] || { echo "install.sh: --prefix needs a folder" >&2; exit 1; }; prefix=$2; shift ;;
		--skill) skill=yes ;;
		-h | --help) sed -n '2,7s/^# \{0,1\}//p' "$0"; exit 0 ;;
		*) echo "install.sh: unknown option $1; see --help" >&2; exit 1 ;;
	esac
	shift
done

here=$(cd "$(dirname "$0")" && pwd)
[ -f "$here/bloodmap" ] || { echo "install.sh: there is no bloodmap beside this script" >&2; exit 1; }
mkdir -p "$prefix/bin"
cp "$here/bloodmap" "$prefix/bin/.bloodmap.new"
chmod 755 "$prefix/bin/.bloodmap.new"
mv "$prefix/bin/.bloodmap.new" "$prefix/bin/bloodmap"
echo "Installed $prefix/bin/bloodmap."
case ":$PATH:" in *":$prefix/bin:"*) ;; *) echo "Note: $prefix/bin is not in PATH." ;; esac
if [ "$skill" = yes ]; then
	"$prefix/bin/bloodmap" skill --install
else
	echo "For coding agents: bloodmap skill --install adds a skill for Claude Code."
fi
