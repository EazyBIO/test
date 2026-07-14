#!/bin/bash
#=============================================================================
# CD-HIT-est 核酸序列聚类脚本
# 功能：合并文件夹中所有 .fa/.fasta/.fna 文件，统一聚类去冗余
# 输出：代表性序列、聚类映射、汇总表、运行日志
#
# 用法：
#   bash cdhit_cluster.sh -i <输入目录> -o <输出目录> [选项]
#
# 参数：
#   -i   输入目录路径（包含 .fa/.fasta/.fna 文件）  [必填]
#   -o   输出目录路径                              [必填]
#   -c   一致性阈值 (0-1)                          [默认: 0.95]
#   -T   线程数                                    [默认: 8]
#   -M   内存上限 (MB)，0=不限制                    [默认: 0]
#
# 示例：
#   bash cdhit_cluster.sh -i /data/sequences -o /data/results
#   bash cdhit_cluster.sh -i /data/seq -o /data/out -c 0.90 -T 16
#=============================================================================

set -euo pipefail

#---------- 默认参数 ----------
INPUT_DIR=""
OUTPUT_DIR=""
THRESHOLD=0.95
THREADS=8
MEMORY=0

#---------- 解析命令行参数 ----------
usage() {
    echo "用法: bash $0 -i <输入目录> -o <输出目录> [-c 阈值] [-T 线程] [-M 内存MB]"
    echo "示例: bash $0 -i /data/sequences -o /data/results -c 0.95 -T 8"
    exit 1
}

while getopts "i:o:c:T:M:h" opt; do
    case $opt in
        i) INPUT_DIR="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        c) THRESHOLD="$OPTARG" ;;
        T) THREADS="$OPTARG" ;;
        M) MEMORY="$OPTARG" ;;
        h) usage ;;
        *) usage ;;
    esac
done

#---------- 参数检查 ----------
if [[ -z "$INPUT_DIR" || -z "$OUTPUT_DIR" ]]; then
    echo "[错误] 必须提供输入目录 (-i) 和输出目录 (-o)"
    usage
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "[错误] 输入目录不存在: $INPUT_DIR"
    exit 1
fi

# 检查 cd-hit-est 是否可用
if ! command -v cd-hit-est &>/dev/null; then
    echo "[错误] 未找到 cd-hit-est，请确认 CD-HIT 已安装并加入 PATH"
    echo "       安装方法: conda install -c bioconda cd-hit"
    exit 1
fi

#---------- 创建输出目录 ----------
mkdir -p "$OUTPUT_DIR"
LOG="$OUTPUT_DIR/cdhit_run.log"

# 日志函数
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"
}

log "=========================================="
log "CD-HIT-est 核酸序列聚类"
log "=========================================="
log "输入目录:   $INPUT_DIR"
log "输出目录:   $OUTPUT_DIR"
log "一致性阈值: $THRESHOLD"
log "线程数:     $THREADS"
log "内存上限:   ${MEMORY}MB (0=不限制)"
log "=========================================="

#---------- Step 1: 查找并合并序列文件 ----------
log "[Step 1] 查找并合并序列文件..."

MERGED="$OUTPUT_DIR/all_merged.fasta"
> "$MERGED"  # 清空（若已存在）

FILE_COUNT=0
SEQ_COUNT=0

# 查找所有 fasta 格式文件（不区分大小写扩展名）
shopt -s nullglob nocaseglob
FA_FILES=("$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fna)
shopt -u nocaseglob

if [[ ${#FA_FILES[@]} -eq 0 ]]; then
    log "[错误] 输入目录中未找到 .fa/.fasta/.fna 文件: $INPUT_DIR"
    exit 1
fi

for fa_file in "${FA_FILES[@]}"; do
    FILE_COUNT=$((FILE_COUNT + 1))
    # 统计该文件序列数（以 > 开头的行数）
    n=$(grep -c '^>' "$fa_file" || true)
    SEQ_COUNT=$((SEQ_COUNT + n))
    log "  发现文件: $(basename "$fa_file")  ($n 条序列)"
    cat "$fa_file" >> "$MERGED"
done

log "共找到 $FILE_COUNT 个文件，合并后总计 $SEQ_COUNT 条序列"
log "合并文件: $MERGED"

#---------- Step 2: 根据阈值确定 word size ----------
# cd-hit-est 的 -n 参数（word size）根据阈值自动选择：
#   0.95-1.0  -> 10
#   0.90-0.95 -> 8
#   0.88-0.90 -> 7
#   0.85-0.88 -> 6
#   0.80-0.85 -> 5
#   0.75-0.80 -> 4
# 使用 awk 进行浮点比较（避免依赖 bc）
WORD_SIZE=$(awk -v t="$THRESHOLD" 'BEGIN {
    if (t >= 0.95)      print 10
    else if (t >= 0.90) print 8
    else if (t >= 0.88) print 7
    else if (t >= 0.85) print 6
    else if (t >= 0.80) print 5
    else                print 4
}')
log "阈值 $THRESHOLD 对应 word size: $WORD_SIZE"

#---------- Step 3: CD-HIT-est 聚类 ----------
log "[Step 2] 运行 cd-hit-est 聚类..."

REP_SEQ="$OUTPUT_DIR/clustered_rep.fasta"

cd-hit-est \
    -i "$MERGED" \
    -o "$REP_SEQ" \
    -c "$THRESHOLD" \
    -n "$WORD_SIZE" \
    -T "$THREADS" \
    -M "$MEMORY" \
    -d 0 \
    -g 1 \
    2>&1 | tee -a "$LOG"

CLSTR_FILE="${REP_SEQ}.clstr"

if [[ ! -f "$REP_SEQ" || ! -f "$CLSTR_FILE" ]]; then
    log "[错误] CD-HIT-est 运行失败，未生成输出文件"
    exit 1
fi

# 统计结果
REP_COUNT=$(grep -c '^>' "$REP_SEQ" || true)
CLUSTER_COUNT=$(grep -c '^>Cluster' "$CLSTR_FILE" || true)
log "聚类完成: $SEQ_COUNT 条序列 -> $CLUSTER_COUNT 个簇, $REP_COUNT 条代表性序列"

#---------- Step 4: 解析 .clstr 生成汇总表 ----------
log "[Step 3] 生成聚类汇总表..."

SUMMARY="$OUTPUT_DIR/cluster_summary.tsv"
echo -e "cluster_id\trepresentative_seq\tmember_count\tmember_list" > "$SUMMARY"

awk '
BEGIN {
    cluster_id = ""
    rep_seq = ""
    member_count = 0
    members = ""
}
/^>Cluster/ {
    # 输出上一个簇
    if (cluster_id != "") {
        sub(/,$/, "", members)
        printf "%s\t%s\t%d\t%s\n", cluster_id, rep_seq, member_count, members
    }
    # 开始新簇: ">Cluster 0"
    cluster_id = $2
    rep_seq = ""
    member_count = 0
    members = ""
    next
}
# 成员行格式: "0\t48nt, >gene1_sampleA... *"  或  "1\t48nt, >gene1_sampleB... at +/100.00%"
/^[0-9]/ {
    # 提取 >seq_id 部分
    match($0, />[^ \t]+/)
    if (RSTART > 0) {
        seq_name = substr($0, RSTART+1, RLENGTH-1)
        # 去掉 CD-HIT 在 .clstr 中添加的截断标记 "..."
        sub(/\.\.\.$/, "", seq_name)
        member_count++
        members = members seq_name ","
        # 带 * 标记的是代表性序列
        if ($0 ~ /\*/) {
            rep_seq = seq_name
        }
    }
}
END {
    if (cluster_id != "") {
        sub(/,$/, "", members)
        printf "%s\t%s\t%d\t%s\n", cluster_id, rep_seq, member_count, members
    }
}
' "$CLSTR_FILE" >> "$SUMMARY"

log "汇总表: $SUMMARY ($(wc -l < "$SUMMARY") 行, 含表头)"

#---------- Step 5: 完成汇总 ----------
log "=========================================="
log "聚类完成！输出文件清单:"
log "=========================================="
log "  1. $MERGED"
log "     合并后的全部序列 ($SEQ_COUNT 条)"
log ""
log "  2. $REP_SEQ"
log "     去冗余代表性序列 ($REP_COUNT 条)"
log ""
log "  3. $CLSTR_FILE"
log "     CD-HIT 原始聚类映射文件"
log ""
log "  4. $SUMMARY"
log "     聚类汇总表 (TSV: cluster_id, representative_seq, member_count, member_list)"
log ""
log "  5. $LOG"
log "     运行日志"
log "=========================================="
log "原始序列数: $SEQ_COUNT"
log "聚类簇数:   $CLUSTER_COUNT"
log "代表序列数: $REP_COUNT"
log "压缩比:     $(awk -v r="$REP_COUNT" -v s="$SEQ_COUNT" 'BEGIN { if (s > 0) printf "%.1f%%", r * 100 / s; else print "N/A" }')"
log "=========================================="
log "全部完成。"
