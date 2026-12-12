# Seconds spent building og and running each image in Actions run 48823669794.
# Exclude checkout, disk setup and artifact upload, now paid once per group.
def seconds:
{
  "ANNOTSV_IMAGE": 28,
  "BCFTOOLS_HTTPS_IMAGE": 8,
  "BCFTOOLS_IMAGE": 944,
  "BEAGLE_IMAGE": 26,
  "BWAMEM2_IMAGE": 1246,
  "BWA_IMAGE": 977,
  "CLAIR3_IMAGE": 1061,
  "CNVPYTOR_IMAGE": 987,
  "DEEPVARIANT_IMAGE": 1085,
  "DELLY_IMAGE": 957,
  "DUPHOLD_IMAGE": 1191,
  "EIGENSOFT_IMAGE": 961,
  "EKLIPSE_IMAGE": 104,
  "EXOMISER_IMAGE": 8,
  "EXPANSIONHUNTER_IMAGE": 814,
  "FASTP_IMAGE": 30,
  "FREEBAYES_IMAGE": 948,
  "GATK_IMAGE": 963,
  "GLNEXUS_IMAGE": 15,
  "GOLEFT_IMAGE": 27,
  "GRIDSS_IMAGE": 1247,
  "HAPLOCHECK_IMAGE": 74,
  "HAPLOGREP3_IMAGE": 64,
  "HAPPY_IMAGE": 1210,
  "HAP_IBD_IMAGE": 1182,
  "HG002_HAPPY_IMAGE": 1182,
  "HG002_TRUVARI_IMAGE": 20,
  "HIPSTR_IMAGE": 51,
  "IBDMIX_IMAGE": 1185,
  "LOCITYPER_IMAGE": 2948,
  "MANTA_IMAGE": 1186,
  "MEGANE_IMAGE": 1274,
  "MINIMAP2_IMAGE": 1200,
  "MINIMAP2_SAMTOOLS_IMAGE": 1259,
  "MOCHA_IMAGE": 889,
  "MOSDEPTH_IMAGE": 961,
  "MULTIQC_IMAGE": 1039,
  "OCTOPUS_IMAGE": 1068,
  "OG_IMAGE": 448,
  "OPTITYPE_IMAGE": 79,
  "PARAPHASE_IMAGE": 59,
  "PARASCOPY_IMAGE": 1036,
  "PCGR_IMAGE": 431,
  "PGSC_FRAPOSA_IMAGE": 15,
  "PGSC_PYYAML_IMAGE": 9,
  "PGSC_REPORT_IMAGE": 25,
  "PGSC_UTILS_IMAGE": 28,
  "PGSC_ZSTD_IMAGE": 6,
  "PHARMCAT_IMAGE": 1024,
  "PICARD_IMAGE": 917,
  "PLINK2_IMAGE": 8,
  "PYPGX_IMAGE": 94,
  "PYTHON_IMAGE": 56,
  "SAMTOOLS_HTTPS_IMAGE": 7,
  "SAMTOOLS_IMAGE": 894,
  "SLIVAR_IMAGE": 12,
  "SNIFFLES_IMAGE": 1217,
  "SOMALIER_IMAGE": 45,
  "STRANGER_IMAGE": 10,
  "STRELKA_IMAGE": 1212,
  "SURVIVOR_IMAGE": 5,
  "T1K_IMAGE": 181,
  "TELOMEREHUNTER_IMAGE": 60,
  "TIDDIT_IMAGE": 1188,
  "VCFANNO_IMAGE": 10,
  "VEP_IMAGE": 1286,
  "VERIFYBAMID2_IMAGE": 41,
  "VNTYPER_IMAGE": 123,
  "WHATSHAP_IMAGE": 16,
  "YLEAF_IMAGE": 47
};

# Longest first, breaking ties by image name and group number. Place new
# images last, charging each an estimated five minutes so they spread out.
def group_images:
  seconds as $weights
  | ([length, 10] | min) as $count
  | sort_by(-($weights[.var] // 0), .var)
  | reduce .[] as $image (
      [range($count) | {id: ., load: 0, images: []}];
      (min_by(.load, .id).id) as $i
      | .[$i].images += [$image]
      | .[$i].load += ($weights[$image.var] // 300))
  | map({group: (.id + 1), images});

# Compare complete selections, including any restricted command row numbers.
# Check the actual matrix even when the pull request picks only a few rows.
. as $picked
| group_images
| [.[].images[]] as $actual
| if ($actual | sort) != ($picked | sort) then
    error("smoke coverage mismatch: missing \($picked - $actual), extra \($actual - $picked), repeated \($actual | group_by(.var) | map(select(length > 1)))")
  else . end
