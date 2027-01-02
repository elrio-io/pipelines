# Tests gene sets with GSEA, and takes the time out of its files and their names, so that
# the same run gives the same files.
#
#   bash gsea.sh <folder of check.R> <details of normalize.R> <details of compare.R> \
#     <permutations> <seed> <smallest set> <largest set> <report folder> <table.tsv>
set -euo pipefail
checked=$1 input=$2 details=$3 permutations=$4 seed=$5 smallest=$6 largest=$7 report=$8 table=$9

{ read -r target; read -r reference; read -r shuffle; read -r target_name; read -r reference_name; } < "$details/gsea.txt"
printf 'gene_set\thigher_in\tgenes\tes\tnes\tpvalue\tfdr\tfwer\tleading_edge\n' > "$table"
if [ "$shuffle" = nothing ]; then
  echo "A group has fewer than 3 samples, which is too few for GSEA, so no gene set was tested."
  mkdir "$report"
  echo '<!doctype html><title>GSEA</title><p>A group has fewer than 3 samples, which is too few for GSEA, so no gene set was tested.</p>' > "$report/index.html"
  exit
fi
case $shuffle in samples) permute=phenotype ;; *) permute=gene_set ;; esac

work=$PWD/tmp/gsea
mkdir -p "$work"
# GSEA keeps settings and temporary files in the home folder.
export JAVA_TOOL_OPTIONS="-Duser.home=$work -Djava.io.tmpdir=$work"
gsea-cli GSEA \
  -res "$details/values.gct" -cls "$details/groups.cls#${target}_versus_${reference}" \
  -gmx "$checked/gene_sets.gmt" -chip "$input/names.chip" -collapse true \
  -permute "$permute" -nperm "$permutations" -rnd_seed "$seed" -set_min "$smallest" -set_max "$largest" \
  -scoring_scheme weighted -metric Signal2Noise -sort real -order descending -norm meandiv \
  -rnd_type no_balance -make_sets true -median false -num 100 -plot_top_x 20 \
  -save_rnd_lists false -zip_report false -rpt_label gsea -out "$work/out"

mv "$work"/out/gsea.Gsea.* "$report"
if ! ls "$report"/gsea_report_for_*.tsv > /dev/null 2>&1; then
  echo "ERROR: GSEA made no report. Its own messages are above." >&2
  exit 1
fi
rm -r "$report/edb"
time=$(awk '$1 == "producer_timestamp" { print $2 }' "$report"/*.rpt)
for file in "$report"/*"$time"*; do
  name=${file##*/}
  mv "$file" "$report/${name//[._]$time/}"
done
sed -i -e "s/[._ ]$time//g" -e "/producer_timestamp/d" \
  -e 's#\(class="date">[^<[]*\)&nbsp\[[^]<]*\]#\1#g' -e "s#$PWD/##g" "$report"/*.html "$report"/*.rpt

# Both of its tables in one, without the columns that are only links.
add() {
  NAME=$2 awk -F '\t' 'NR > 1 { print $1 "\t" ENVIRON["NAME"] "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $8 "\t" $9 "\t" $11 }' \
    "$report/gsea_report_for_$1.tsv" >> "$table"
}
add "$target" "$target_name"
add "$reference" "$reference_name"
