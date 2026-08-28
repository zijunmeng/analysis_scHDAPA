#!/bin/bash
#===============================================================================
# 将 RBP/miRNA track 数据导出到前端数据库目录
#
# 按数据集导出到各自的 summary/<GSE>/mechanism/ 下
#
# 用法:
#   bash 02_export_to_db.sh -g GSE106543
#   bash 02_export_to_db.sh -l gse_list.txt
#===============================================================================

SRC_ROOT="/s1/SHARE/03_scHDAPA/analysis"
DB_ROOT="/s1/SHARE/mengzijun/01_project/20_scapadb-project/data_warehouse/raw_csv/summary"

show_help() {
    echo "用法: bash 02_export_to_db.sh [选项]"
    echo "  -g, --gse <ID>       单个 GSE"
    echo "  -l, --list <file>    GSE 列表文件"
    echo "  -s, --source <dir>   分析根目录 (默认: ${SRC_ROOT})"
    echo "  -d, --db-root <dir>  数据库根目录 (默认: ${DB_ROOT})"
    exit 0
}

export_one() {
    local gse="$1"
    local src="${SRC_ROOT}/${gse}/outputs/apa/mechanism"
    local dst="${DB_ROOT}/${gse}/mechanism"

    if [[ ! -d "$src" ]]; then
        echo "  [${gse}] 跳过: mechanism 目录不存在"
        return 1
    fi

    # 检查是否有 bed.gz 文件
    local has_rbp=false has_mirna=false
    [[ -f "${src}/rbp_binding_sites.bed.gz" ]] && has_rbp=true
    [[ -f "${src}/mirna_targets.bed.gz" ]] && has_mirna=true

    if ! $has_rbp && ! $has_mirna; then
        if [[ -f "${src}/.empty_mechanism_result" ]]; then
            mkdir -p "$dst"
            cp "${src}/.empty_mechanism_result" "${dst}/"
            echo "  [${gse}] 空结果: 已处理但无可生成 track"
            return 0
        fi
        echo "  [${gse}] 跳过: 没有 track 文件"
        return 1
    fi

    mkdir -p "$dst"

    local copied=0
    for f in rbp_binding_sites.bed.gz rbp_binding_sites.bed.gz.tbi \
             mirna_targets.bed.gz mirna_targets.bed.gz.tbi \
             gene_rbp_mirna_summary.csv; do
        if [[ -f "${src}/${f}" ]]; then
            cp "${src}/${f}" "${dst}/"
            copied=$((copied + 1))
        fi
    done

    local total_size=$(du -sh "$dst" 2>/dev/null | cut -f1)
    echo "  [${gse}] ${copied} 个文件, ${total_size}"
    return 0
}

GSE_ID=""
GSE_LIST=""

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--gse) GSE_ID="$2"; shift 2 ;;
        -l|--list) GSE_LIST="$2"; shift 2 ;;
        -s|--source) SRC_ROOT="$2"; shift 2 ;;
        -d|--db-root) DB_ROOT="$2"; shift 2 ;;
        -h|--help) show_help ;;
        *) echo "未知选项: $1"; exit 1 ;;
    esac
done

if [[ -n "$GSE_LIST" ]]; then
    [[ ! -f "$GSE_LIST" ]] && echo "错误: $GSE_LIST 不存在" && exit 1
    TOTAL=$(grep -c '^GSE' "$GSE_LIST" || true)
    SUCCESS=0; FAIL=0

    echo "导出 RBP/miRNA track → ${DB_ROOT}/<GSE>/mechanism/"
    echo ""

    while IFS= read -r line; do
        [[ -z "$line" || ! "$line" =~ ^GSE ]] && continue
        gse=$(echo "$line" | tr -d '[:space:]')
        if export_one "$gse"; then
            SUCCESS=$((SUCCESS + 1))
        else
            FAIL=$((FAIL + 1))
        fi
    done < "$GSE_LIST"

    echo ""
    echo "完成: 成功=${SUCCESS} 跳过=${FAIL} 总计=${TOTAL}"

elif [[ -n "$GSE_ID" ]]; then
    export_one "$GSE_ID"
else
    echo "错误: 必须指定 -g 或 -l"
    show_help
fi
