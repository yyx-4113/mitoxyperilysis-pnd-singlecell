# GitHub 存档操作手册（中文）

本仓库：`https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell`（公开，MIT，单作者）。

本文件是操作流程，不是稿件内容。稿件的数据可用性声明只引用**标签与校验和文件**，不引用本文件。

---

## 0. 铁律（每次操作前看一遍）

1. **绝不把 token / 密码写进命令行、文件或提交信息。** 用 `gh auth login` 的 keyring 凭据，或交互式输入。
2. **`data/` 永不入库。** 2.8 GB 原始 GEO 下载，且 `PMC12875127.xml` 是出版社全文，不可再分发。`.gitignore` 已排除，不要用 `git add -f` 绕过。
3. **不用 `--force` 推送到已发布标签。** 已发布标签对应的内容一旦被替换，稿件里引用的 `v0.2.0` 就指向了不同的字节。
4. **提交前跑完三道门**（稿件 43/43、图 34/34、假阳性探针）与 `make_manifest --check`。
5. **校验和文件必须由脚本生成**，不手抄、不编辑。

---

## 1. 一次性准备

```bash
gh auth status                 # 必须显示 yyx-4113，scope 含 repo
git config user.name  "Yongxin Yang"
git config user.email "960856791@qq.com"
```

## 2. 首次入库

```bash
cd <仓库根目录>                 # 本机为 D:/2026.11/线粒体裂解死亡
python tools/make_manifest.py  # 生成 MANIFEST.sha256（228 文件 / 约 18.3 MB）
git init -b main
git add -A
git status --short | head      # 确认没有 data/、没有 .workbuddy/、没有凭据文件
git commit -m "v0.2.0: reproducible package for the detection-rate-matched null-set methods note"
```

**提交前必须验证对象库字节 = 工作区字节**，否则 Windows 上的自动换行转换会让清单与克隆结果不符：

```bash
python - <<'PY'
import hashlib, subprocess
from pathlib import Path
bad=[l.split('  ',1)[1] for l in Path('MANIFEST.sha256').read_text(encoding='utf-8').splitlines()
     if l.strip() and hashlib.sha256(subprocess.run(['git','show',':'+l.split('  ',1)[1]],
     capture_output=True).stdout).hexdigest()!=l.split('  ',1)[0]]
print('mismatches:', len(bad), bad[:3])
PY
```

## 2.1 两个字节级陷阱（2026-12-01 实际踩过）

| 现象 | 根因 | 处理 |
|---|---|---|
| CI 报 156 个文件哈希不符，本机 `--check` 却通过 | `git add` 把 CRLF 规范成 LF 存库，清单按工作区 CRLF 计算 | `.gitattributes` 写 `* -text`；文本统一 LF；重建索引后逐文件比对 |
| 每次重跑都有一批文件"变了" | Python `write_text` 在 Windows 上把 `\n` 翻成 `\r\n` | 所有写入显式 `newline="\n"` |
| 图每次都变，但尺寸不变 | matplotlib 默认往 PDF 写 `CreationDate` | `savefig(..., metadata={"CreationDate": None, "ModDate": None})` |
| 只改了几行文档，`git diff` 却显示整文件重写 | Windows 编辑器/工具保存时写 CRLF | 提交前统一归一，再 `make_manifest` |

**判据**：连续跑两次构建，全部产物 SHA-256 必须相同；否则"校验和"只是装饰，不能证明任何事。

## 3. 打标签并推送

```bash
git tag -a v0.2.0 -m "Methods note v0.2.0: numbers gated against artifacts; manuscript 43/43"
git remote add origin https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell.git
git push -u origin main
git push origin v0.2.0        # 触发 .github/workflows/release.yml
```

## 4. 发布后核验（三项都要做，缺一不可）

```bash
# ① 远端提交与本地一致
git ls-remote --tags origin v0.2.0
git rev-parse v0.2.0

# ② 标签内容里确有稿件，且与本地字节一致
gh api repos/yyx-4113/mitoxyperilysis-pnd-singlecell/contents/direction-02-methods/docs?ref=v0.2.0 \
  --jq '.[].name'
sha256sum direction-02-methods/docs/detection-rate-matched-null-sets_v0.2.md

# ③ CI 结果
gh run list --limit 3
gh release view v0.2.0
```

核验通过后，稿件 §5 的声明才是真的。**在核验通过之前，不要在任何投稿系统里勾选"数据已公开可用"。**

## 5. 稿件改动后的重新存档

数字级改动（重跑分析、修订数值）：

```bash
cd direction-02-methods
python pipeline/01_build_manuscript.py
python pipeline/02_gate_manuscript.py
python pipeline/04_gate_figures.py
python pipeline/06_false_positive_probe.py
cd ..
python tools/make_manifest.py          # 重新生成，绝不手改
git add -A && git commit -m "v0.2.x: <what changed>"
git tag -a v0.2.1 -m "..." && git push origin main && git push origin v0.2.1
```

**同时改稿件的 tag 引用**：§5 里写的是 `v0.2.0`，换标签必须同步改 `01_build_manuscript.py` 的 §5 文本与 `manuscript_checks.py` 的 `data-availability-tag` needle，否则 gate 会拦下（这是设计意图）。

仅措辞改动（数字不变）：同样重跑 gate；假阳性探针会验证"措辞变了但数字对"仍能通过。

## 6. 回滚

- 未推送：`git reset --soft HEAD~1`（保留改动）。
- 已推送但未发版：新建一个修正提交，**不要** `push --force`。
- 已发版：发新标签（如 `v0.2.1`），在 release note 里写明废弃 `v0.2.0` 的原因。已发布标签永久保留，作为历史记录。

## 7. 本次存档的实际结果

| 项 | 值 |
|---|---|
| 仓库 | `yyx-4113/mitoxyperilysis-pnd-singlecell`（public） |
| 标签 | `v0.2.0`（tag 对象 `fad86ec8…` → 提交 `c039413`） |
| 入库文件数 | 228（18.3 MB，不含 `data/`） |
| 校验和 | `MANIFEST.sha256`，由 `tools/make_manifest.py` 生成，`--check` 自检 OK；索引对象逐文件比对 0 处不符 |
| CI | tag 触发：manifest 校验 → 重建稿件 → 稿件门 43/43 → 图门 34/34 → 格式检查 → 打包发布，13 秒通过 |
| 发布附件 | `mitoxyperilysis-pnd-singlecell-v0.2.0.zip`（598,339 B）+ `MANIFEST.sha256`（24,226 B） |
| 端到端核验 | 下载 zip 后，稿件 `ce8e894d…`、manifest JSON `babe018c…`、图 PNG `4a1e3607…`、`MANIFEST.sha256` 与本地逐一相符 |

**推送权限的现实约束**：`gh` 的 OAuth token 只有 `gist / read:org / repo` 三个 scope，缺少 `workflow`，因此推送含 `.github/workflows/` 的提交会被拒（"refusing to allow an OAuth App to create or update workflow"）。两条路：`gh auth refresh -s workflow`（需交互授权），或改用 SSH（本机 `~/.ssh/id_ed25519` 已注册，实测 `ssh -T git@github.com` 返回 `Hi yyx-4113!`）。本次用 SSH。

**标签重切记录**：`v0.2.0` 重切两次，均在发布包 downloadCount = 0 时完成，原因见 §2.1 的两个字节级缺陷；旧提交 `d07b98d`、`b872b59` 保留在历史中。已发布且被引用的标签不得强推。

## 8. 遗留事项

1. 中国作者 APC 分层价、目标刊正文字数上限等未核实项见 `direction-02-methods/docs/journal-selection_v0.3.md` §6，**不要凭记忆填**。
2. 若日后需要长期归档，可在接收后把 release 打包上传 Zenodo 取 DOI；当前 README 与 §5 均未声称有 Zenodo DOI。

---

## 12. v0.3.0 发布记录（2026-12-02）

v0.2.0 的发布记录（§1–§11）作为历史保留，**不复用、不强推**。v0.3.0 是新标签，内容差异为 Round 3/4 评审后的实质性修订（见 `direction-02-methods/docs/peer-review-round3_v0.2.md`）。

| 项 | 值 |
|---|---|
| 标签 | `v0.3.0` |
| 稿件 | `direction-02-methods/docs/detection-rate-matched-null-sets_v0.3.md` |
| 新增脚本 | `08_verify_independence_marginals.py`、`09_simulation_calibration.py`、`10_cell_level_audit.py` |
| 新增产物 | `independence_marginal_audit.json`、`simulation_calibration.json`、`positive_cell_audit.json` |
| 新增图 | `fig_detection-rate-matched-null-sets_calibration.{png,pdf}` |
| 质量门 | 稿件 74/74（短语负向 74/74、数字负向 89/89）；图 52/52（变异 44/44）；端到端 6/6；假阳性探针 18/18；BMC COMPLIANT |

**发版前必做**（顺序不可颠倒）：

```bash
cd "D:/2026.11/线粒体裂解死亡"
python direction-02-methods/pipeline/01_build_manuscript.py
python direction-02-methods/pipeline/02_gate_manuscript.py
python direction-02-methods/pipeline/03_figures.py
python direction-02-methods/pipeline/04_gate_figures.py
python direction-02-methods/pipeline/05_negative_controls_e2e.py
python direction-02-methods/pipeline/06_false_positive_probe.py
python direction-02-methods/pipeline/07_format_check.py
python tools/make_manifest.py
git add -A && git commit -m "v0.3.0: exact-union expectation, synthetic calibration, cell-level audit"
git tag -a v0.3.0 -m "Methods article v0.3.0: 74/74 gates; BMC-compliant Research article"
git push origin main && git push origin v0.3.0
```

**注意**：`01_build_manuscript.py` 的 Declarations 里写死了 `release tag \`v0.3.0\``，`manuscript_checks.py` 的 `data-availability-tag` needle 也断言它。换标签必须同时改这两处，否则 gate 直接拦下——这是设计意图，不是缺陷。

---

## 13. v0.4.0 发布记录（2026-12-03）

v0.4.0 是**语言修订版**：只改表达，不改任何数值。凭据不是声明，而是门在**未修改任何期望值**的情况下重跑通过（74/74、89/89）。

| 项 | 值 |
|---|---|
| 标签 | `v0.4.0` → 提交 `f39be80` |
| 稿件 | `direction-02-methods/docs/detection-rate-matched-null-sets_v0.4.md` |
| 新增文档 | `language-revision_v0.4.md`、`journal-recommendation_v0.4.md`、`number-audit_v0.4.md` |
| 新增脚本 | `pipeline/11_build_submission_package.py` |
| 发布包 | `mitoxyperilysis-pnd-singlecell-v0.4.0.zip`（876 KB） |

**本次踩到并修掉的一个坑**：`tools/make_manifest.py` 只认自己的 `SKIP_DIRS`，**不读 `.gitignore`**。`submission/` 被 git 忽略、却仍被哈希进 MANIFEST，于是干净的 checkout 上 10 个文件 MISSING，CI 直接红。修法是把 `submission` 加进 `SKIP_DIRS`（派生目录本就不该进清单），而不是让 workflow 放宽判断。

**重切标签的记录**：首次 `v0.4.0` 指向 `ae7914b`（CI 失败、未生成任何 release 资产），确认 `gh release view v0.4.0` = "release not found" 后删除并重切到 `f39be80`。失败的那次 run 记录保留在 Actions 历史里，不删——它记录的是"当时确实红过"。

**发版前必做**（顺序不可颠倒）：

```bash
cd "D:/2026.11/线粒体裂解死亡"
python direction-02-methods/pipeline/01_build_manuscript.py
python direction-02-methods/pipeline/02_gate_manuscript.py
python direction-02-methods/pipeline/04_gate_figures.py
python direction-02-methods/pipeline/05_negative_controls_e2e.py
python direction-02-methods/pipeline/06_false_positive_probe.py
python direction-02-methods/pipeline/07_format_check.py
python direction-02-methods/pipeline/11_build_submission_package.py
python tools/make_manifest.py --check     # 必须 OK 再提交
```
