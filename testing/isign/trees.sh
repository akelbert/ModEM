# The sources of the ISIGN validation trees, sourced by validate_isign.sh and
# validate_isign_sph.sh (docs/positive_isign_plan.md).
#
#   isign_sources <source> <root> <make>
#     sets PLUS_SRC and MINUS_SRC, the sources of the trees plus (ISIGN = +1) and minus (-1),
#     and ISIGN_MODE:
#       flag  <source> has the CMake option ISIGN_PLUS (spherical-sff): plus and minus are both
#             <source>, built with ISIGN=+1 and ISIGN=-1 (build_gnu.sh, build_intel.bat)
#       copy  <source> sets ISIGN in math_constants.f90 (e.g. upstream develop): the other
#             tree is a copy of its working tree (without .git and build-*) at <root>/src-alt
#             with the other value. (A copy, not git: git in WSL cannot read Windows worktrees.)
#             The copy is made when <make> is 1 or it does not exist yet.
#   tree_isign <tree>   the ISIGN to build <tree> with: plus +1, minus and ref -1
#
# In both modes the build scripts get ISIGN, so a reused build directory follows it.

isign_sources() {
    local src=$1 root=$2 make=$3 mc v alt
    if grep -q 'ISIGN_PLUS' "$src/CMakeLists.txt" 2>/dev/null; then
        ISIGN_MODE=flag; PLUS_SRC=$src; MINUS_SRC=$src
        return 0
    fi
    ISIGN_MODE=copy
    mc=f90/UTILS/math_constants.f90
    v=$(grep -E '^ *integer, parameter *:: *ISIGN *= *[+-]1' "$src/$mc" | grep -oE '[+-]1' | head -1)
    case $v in
        +1) alt=-1 ;;
        -1) alt=+1 ;;
        *) echo "isign_sources: no ISIGN_PLUS option and no ISIGN = +-1 in $src/$mc" >&2; return 1 ;;
    esac
    local A=$root/src-alt
    if [ "$make" = 1 ] || [ ! -f "$A/$mc" ]; then
        rm -rf "$A"; mkdir -p "$A"
        ( cd "$src" && tar --exclude='./build-*' --exclude=./.git -cf - . ) | tar -x -C "$A"
        sed -i "s/^\( *integer, parameter *:: *ISIGN *= *\)[+-]1/\1$alt/" "$A/$mc"
    fi
    [ "$(grep -E '^ *integer, parameter *:: *ISIGN *= *[+-]1' "$A/$mc" | grep -oE '[+-]1' | head -1)" = "$alt" ] \
        || { echo "isign_sources: could not set ISIGN = $alt in $A/$mc" >&2; return 1; }
    if [ "$v" = +1 ]; then PLUS_SRC=$src; MINUS_SRC=$A; else PLUS_SRC=$A; MINUS_SRC=$src; fi
}

tree_isign() { if [ "$1" = plus ]; then echo +1; else echo -1; fi; }
