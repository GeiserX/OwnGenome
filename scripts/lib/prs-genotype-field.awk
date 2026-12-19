# Choose the field used to score a single-sample VCF. DS is safe only when
# it is declared and every selected record is biallelic.
/^##FORMAT=<ID=DS,/ { ds = 1; next }
/^#/ { next }
$5 ~ /,/ { multi = 1 }
END { print (ds && !multi ? "DS" : "GT") }
