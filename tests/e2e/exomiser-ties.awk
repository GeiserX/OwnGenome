# The two DOCK8 diagnoses observed at the same scores in the Pfeiffer quartet
# (Exomiser 15.1.0). Canonicalize only that pair, never arbitrary names from
# the run under test. Keep all other genes, scores and report fields intact.
BEGIN {
    FS = OFS = "\t"
    orpha = "Combined immunodeficiency due to DOCK8 deficiency (ORPHA:217390)"
    omim = "Hyper-IgE syndrome 2, autosomal recessive, with recurrent infections (OMIM:243700)"
}
NR == 1 && $1 == "rank" {
    for (i = 1; i <= NF; i++) col[$i] = i
}
NF > 1 && $col["gene"] == "DOCK8" && $col["moi"] == "AR" &&
    $col["exomiser_score"] == 0.005 && $col["phenotype_score"] == 0.539 &&
    $col["variant_score"] == 0.550 && $col["disease"] == orpha {
    $col["disease"] = omim
}
# A rank can describe several variants, each with its own linked disease.
/^[0-9]+\. DOCK8 \(autosomal recessive\): Exomiser score 0\.005 \(symptom match 0\.539, variant 0\.550\)\./ {
    from = ", linked disease " orpha ","
    while ((pos = index($0, from)) > 0)
        $0 = substr($0, 1, pos - 1) ", linked disease " omim "," substr($0, pos + length(from))
}
{ print }
