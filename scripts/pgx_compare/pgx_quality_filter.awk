# NGS-UI PGx comparison: genotype-quality filter for PGX_GVCF output.
# Non-reference calls with GQ < min_gq or DP < min_dp (0 = not checked), or,
# with use_filter=1, a FILTER other than PASS or "." (e.g. GATK LowQual), are
# rewritten to 0/0 (mode=ref, like the DRAGEN star allele caller) or ./.
# (mode=nocall). Rewritten calls are listed in the file named by changes.
BEGIN {
    FS = OFS = "\t"
    print "CHROM", "POS", "REF", "ALT", "GT", "GQ", "DP", "AD", "FILTER", "NEW_GT" > changes
}
/^#/ { print; next }
{
    n = split($9, key, ":")
    m = split($10, val, ":")
    gi = 0; gt = "."; gq = "."; dp = "."; ad = "."
    for (i = 1; i <= n; i++) {
        if (key[i] == "GT") { gi = i; gt = val[i] }
        else if (key[i] == "GQ" && i <= m) gq = val[i]
        else if (key[i] == "DP" && i <= m) dp = val[i]
        else if (key[i] == "AD" && i <= m) ad = val[i]
    }
    if (dp !~ /^[0-9]+$/ && match($8, /(^|;)DP=[0-9]+/)) {
        dp = substr($8, RSTART, RLENGTH)
        sub(/.*DP=/, "", dp)
    }
    nonref = 0
    na = split(gt, allele, /[\/|]/)
    for (i = 1; i <= na; i++) if (allele[i] != "0" && allele[i] != ".") nonref = 1
    fail = 0
    if (nonref && min_gq > 0 && (gq !~ /^[0-9]+$/ || gq + 0 < min_gq)) fail = 1
    if (nonref && min_dp > 0 && (dp !~ /^[0-9]+$/ || dp + 0 < min_dp)) fail = 1
    if (nonref && use_filter + 0 > 0 && $7 != "PASS" && $7 != ".") fail = 1
    if (fail && gi) {
        new = gt
        gsub(/[^\/|]+/, (mode == "nocall" ? "." : "0"), new)
        print $1, $2, $4, $5, gt, gq, dp, ad, $7, new > changes
        val[gi] = new
        s = val[1]
        for (i = 2; i <= m; i++) s = s ":" val[i]
        $10 = s
    }
    print
}
