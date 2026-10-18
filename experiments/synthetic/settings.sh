# Sourced by run_full_1m.sh and run_gradient.sh: reads settings.tsv (same directory).
#
# SETTING_NAMES             every setting the file defines, in file order
# SETTING_TOOLS             the tools whose result depends on the setting (--exclude names)
# load_setting <name>       sets LENGTH_TOL SEQ_JACCARD SEQ_EDIT_FRAC ENDPOINT_ANI
#                           BLAT_SIMILARITY CLUMPIFY_SUBS CDHIT_E DUPAWAY_COMPARE; returns 1 for an
#                           unknown name
# expand_settings <spec>    'all' or a comma list -> space-separated names; exits on an unknown one
SETTINGS_TSV="$(dirname "${BASH_SOURCE[0]}")/settings.tsv"
SETTING_TOOLS=(duplo telsvirus clumpify cdhitdup dupaway)
read -ra SETTING_NAMES <<< "$(awk -F'\t' '!/^#/ && $1 != "setting" && NF { printf "%s ", $1 }' "$SETTINGS_TSV")"

load_setting() {
    local row
    row="$(awk -F'\t' -v s="$1" '!/^#/ && $1 == s' "$SETTINGS_TSV")"
    [ -n "$row" ] || return 1
    IFS=$'\t' read -r _ LENGTH_TOL SEQ_JACCARD SEQ_EDIT_FRAC ENDPOINT_ANI \
        BLAT_SIMILARITY CLUMPIFY_SUBS CDHIT_E DUPAWAY_COMPARE <<< "$row"
}

expand_settings() {
    local spec="$1" s out=""
    # 'all' runs moderate first: it is the headline result and the only setting that runs every
    # tool, so it is the one to have if a long job is cut short.
    [ "$spec" = "all" ] && spec="moderate,$(printf '%s\n' "${SETTING_NAMES[@]}" | grep -vx moderate | paste -sd,)"
    for s in ${spec//,/ }; do
        load_setting "$s" || {
            echo "ERROR: unknown setting '$s'. Defined in $SETTINGS_TSV: ${SETTING_NAMES[*]} (or all)" >&2
            exit 1; }
        out="$out $s"
    done
    echo "${out# }"
}
