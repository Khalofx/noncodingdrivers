# ELEMENT_FLAGS_TABLE: element-level support and mask fractions, one row per element id.
# Format adapter: counts and fractions only. Inputs, in this order:
#   1. bedtools coverage of the catalogue fragments by the callable territory (Umap k100 minus
#      ENCODE Blacklist v2): chrom start end element_id count covered length fraction
#   2. bedtools intersect -wa -wb of FLAGS_BED with the catalogue: 10 flag columns + chrom start end element_id
# A row (sample, variant) that touches two fragments of one element counts once.
#   n_mutations, n_patients, max_sample_fraction (largest share of one patient): the rows of the
#     mutation classes the callers test. These are the SNVs (single-base ACGT on both sides) and,
#     with -v test_indels=1 (--test_indels), the insertions and deletions in '-' notation of at most
#     indel_max_size upper-case ACGT bases: the rule of the ACTIVEDRIVERWGS and ONCODRIVEFML adapters.
#   n_rows_not_tested: the element's other rows (multi-base substitutions; indels when they are not
#     tested or are longer than the limit). No caller tests them, so they are not support.
#   frac_in_blacklist_v2, frac_in_segdup, frac_in_low_mappability: share of all the element's rows
#     (n_mutations + n_rows_not_tested)
#   mean_umap_unique_fraction (all rows); frac_germline_pop_common (over rows with a germline result)
#   element_bp, callable_bp, callable_fraction: element territory in callable sequence
# Elements without a mutation keep their territory columns; their mutation columns are 0 or NA.
function frac(a, b) { return b > 0 ? sprintf("%.6g", a / b) : "NA" }
# key = chrom:pos:ref:alt (flags_bed.awk)
function tested(key,    f, n, ref, alt) {
    n = split(key, f, ":"); ref = f[n - 1]; alt = f[n]
    if (ref ~ /^[ACGTacgt]$/ && alt ~ /^[ACGTacgt]$/) return 1
    if (!test_indels) return 0
    if (alt == "-" && ref ~ /^[ACGT]+$/ && length(ref) <= indel_max_size + 0) return 1
    if (ref == "-" && alt ~ /^[ACGT]+$/ && length(alt) <= indel_max_size + 0) return 1
    return 0
}
ARGIND == 1 {
    id = $4
    if (!(id in bp)) order[++n_el] = id
    bp[id] += $7; cbp[id] += $6
    next
}
{
    id = $14; row = $4 SUBSEP $5
    if ((id, row) in seen) next
    seen[id, row] = 1
    na[id]++
    if ($6 == "true") nbl[id]++
    if ($7 == "true") nsd[id]++
    if ($8 == "true") nlm[id]++
    um[id] += $9
    if ($10 == "true" || $10 == "false") { ng[id]++; if ($10 == "true") ngc[id]++ }
    if (!tested($5)) { nu[id]++; next }
    nm[id]++
    if (!((id, $4) in pat)) { pat[id, $4] = 0; np[id]++ }
    pat[id, $4]++
    if (pat[id, $4] > maxp[id]) maxp[id] = pat[id, $4]
}
END {
    print "element_id", "n_mutations", "n_patients", "max_sample_fraction", "frac_in_blacklist_v2", "frac_in_segdup",
          "frac_in_low_mappability", "mean_umap_unique_fraction", "frac_germline_pop_common",
          "element_bp", "callable_bp", "callable_fraction", "n_rows_not_tested"
    for (i = 1; i <= n_el; i++) {
        id = order[i]; m = nm[id] + 0; a = na[id] + 0
        print id, m, np[id] + 0, frac(maxp[id], m), frac(nbl[id], a), frac(nsd[id], a), frac(nlm[id], a),
              frac(um[id], a), frac(ngc[id], ng[id]), bp[id], cbp[id], frac(cbp[id], bp[id]), nu[id] + 0
    }
}
