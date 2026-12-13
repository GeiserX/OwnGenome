# shellcheck shell=sh
# PyPGx 0.26.0 joins two lists from an unordered set in predict_alleles.
# Patch only the serializer in a task-local copy of the installed package.
# Refuse a changed layout so a version bump cannot silently lose the fix.
pypgx_root=$(mktemp -d) || exit 1
trap 'rm -rf "$pypgx_root"' EXIT
pypgx_bin=$(command -v pypgx) || exit 1
for pkg in "${pypgx_bin%/*}"/../lib/*/site-packages/pypgx; do
    [ -f "$pkg/api/utils.py" ] || continue
    cp -R "$pkg" "$pypgx_root/" || exit 1
    # Never import bytecode from the original installation.
    rm -rf "$pypgx_root/pypgx/api/__pycache__" || exit 1
    awk '
        /^                variants = \047,\047\.join\(star_alleles\[allele\]\)$/ {
            keys++
            print "                ordered_variants = sorted(star_alleles[allele])"
            sub(/star_alleles\[allele\]/, "ordered_variants")
            next_line = NR + 1
        }
        NR == next_line && /^                fractions = .* for x in star_alleles\[allele\]\]\)$/ {
            values++
            sub(/star_alleles\[allele\]/, "ordered_variants")
        }
        { print }
        END { if (keys != 1 || values != 1) exit 1 }
    ' "$pkg/api/utils.py" > "$pypgx_root/pypgx/api/utils.py" || {
        echo "Unexpected PyPGx VariantData writer" >&2
        exit 1
    }
    export PYTHONPATH="$pypgx_root${PYTHONPATH:+:$PYTHONPATH}"
    break
done
[ -f "$pypgx_root/pypgx/api/utils.py" ] || {
    echo "Cannot find the installed PyPGx writer" >&2
    exit 1
}
