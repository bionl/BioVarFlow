# scripts/resolve_consensus_conflicts.awk
#
# Cleans the split (bcftools norm -m -any) consensus VCF so every row is an
# allele the sample actually carries, and every position describes at most
# one diploid genotype. Runs after the tiered DP/GQ/QUAL filter, so a call
# that failed its tier never competes here.
#
# Per record:
#   * ALT="*"       dropped. A spanning-deletion placeholder, not an allele;
#                   gnomAD does not count it and the DB would treat it as one.
#   * no ALT copy   dropped (GT 0/0, 0, ./.). Splitting a 1/2-style site where
#                   one ALT is not carried leaves these behind; they are PASS
#                   but the sample is not a carrier.
#
# Per position (same CHROM+POS, i.e. how the DB groups a multiallelic site):
#   The ALT copies across all remaining records must fit the ploidy (2, or 1
#   for a haploid GT). A real split 1/2 site does (1/0 + 0/1 = 2). More than
#   that means DeepVariant and HaplotypeCaller described one event in
#   different ways (typically a DV SNV 1/1 plus two HC repeat-length indels),
#   and keeping both would make the site look multiallelic.
#   Resolution, deterministic: records are taken in caller priority
#   DV_HC > DV > HC and kept while they still fit the ploidy; the rest are
#   dropped. DV_HC records carry DeepVariant's genotype (bcftools isec
#   writes the first file's record), and DeepVariant is the stronger caller
#   in repeats, hence DV ahead of HC.
#   A position that still holds both a DV-only and an HC-only record keeps
#   the DV one: each caller saw a different single allele and neither saw
#   the other's, which is one event described two ways, not a 1/2 site.
#   Real 1/2 sites (one caller reporting both alleles) are kept as they are.
#
# Input must be position-sorted (bcftools concat -a output is), so records of
# one position are adjacent. Every dropped record is written to `droplog` with the
# reason. Plain POSIX awk: runs in the busybox awk of the bcftools container.
#
# Usage: awk -v droplog=dropped.tsv -f resolve_consensus_conflicts.awk in.vcf > out.vcf

BEGIN {
    FS = OFS = "\t"
    if (droplog == "") droplog = "/dev/stderr"
    print "CHROM", "POS", "REF", "ALT", "GT", "CALLERS", "REASON" > droplog
    n = 0
}

/^#/ { print; next }

{
    gt = $10; sub(/:.*/, "", gt)
    callers = "NA"
    if (match($8, /(^|;)CALLERS=[^;]*/)) {
        callers = substr($8, RSTART, RLENGTH)
        sub(/^;?CALLERS=/, "", callers)
    }

    if ($5 == "*")      { drop($0, gt, callers, "spanning_deletion_star"); next }

    m = split(gt, a, /[\/|]/)
    copies = 0
    for (i = 1; i <= m; i++) if (a[i] != "0" && a[i] != ".") copies++
    if (copies == 0)    { drop($0, gt, callers, "not_carried"); next }

    key = $1 SUBSEP $2
    if (n > 0 && key != cur) flush()
    cur = key
    n++
    L[n] = $0; C[n] = copies; G[n] = gt; K[n] = callers
    R[n] = (callers == "DV_HC") ? 0 : ((callers == "DV") ? 1 : 2)
    if (m > ploidy) ploidy = m
}

END {
    if (n > 0) flush()
    printf "resolve_consensus_conflicts: dropped star=%d not_carried=%d over_ploidy=%d dv_vs_hc=%d (conflicts at %d positions)\n", \
        dropped["spanning_deletion_star"], dropped["not_carried"], \
        dropped["caller_conflict_over_ploidy"], dropped["caller_conflict_dv_vs_hc"], conflicts > "/dev/stderr"
}

function drop(line, gt, callers, reason,    f) {
    split(line, f, "\t")
    print f[1], f[2], f[4], f[5], gt, callers, reason > droplog
    dropped[reason]++
}

function flush(    i, tot, rank, used, has_dv, has_hc, hit) {
    tot = 0
    for (i = 1; i <= n; i++) { tot += C[i]; keep[i] = 1 }
    hit = 0

    # Rule 1: ALT copies over the ploidy.
    if (tot > ploidy) {
        used = 0
        for (i = 1; i <= n; i++) keep[i] = 0
        for (rank = 0; rank <= 2; rank++)
            for (i = 1; i <= n; i++)
                if (R[i] == rank) {
                    if (used + C[i] <= ploidy) { keep[i] = 1; used += C[i] }
                    else drop(L[i], G[i], K[i], "caller_conflict_over_ploidy")
                }
        hit = 1
    }

    # Rule 2: DV-only and HC-only records left at one position. Each caller
    # saw a different single allele and neither saw the other's, so this is
    # one event described two ways, not a 1/2 site (a real 1/2 is reported as
    # such by at least one caller and survives as DV_HC+x or HC+HC / DV+DV).
    has_dv = has_hc = 0
    for (i = 1; i <= n; i++) if (keep[i]) { if (K[i] == "DV") has_dv = 1; if (K[i] == "HC") has_hc = 1 }
    if (has_dv && has_hc) {
        for (i = 1; i <= n; i++)
            if (keep[i] && K[i] == "HC") { keep[i] = 0; drop(L[i], G[i], K[i], "caller_conflict_dv_vs_hc") }
        hit = 1
    }

    for (i = 1; i <= n; i++) if (keep[i]) print L[i]
    if (hit) conflicts++
    for (i = 1; i <= n; i++) { delete L[i]; delete C[i]; delete G[i]; delete K[i]; delete R[i]; delete keep[i] }
    n = 0; ploidy = 0
}
