# ChuanFlow 独立实验验证数据库

本目录是仓库的**外部实验/现场真值数据库**：所有用于对照公开测量数据的文件
都登记在 `manifest.tsv` 并有一个在册 ctest 消费它。纪律（沿用仓库既有约定）：

1. **禁止合成数据**。每个数据集必须是公开发表的实验/现场测量，逐字转录
   （或明确记录换算），不得编造、插值或"补点"。
2. **逐行溯源**。数据集文件开头必须带注释溯源块：出处作者/年份、获取途径
   （URL / DOI / hdl / CORE / 机构库），以及列名与单位说明。在 `manifest.tsv`
   的 `source` / `license` 列重复写明引用与可用性。
3. **一个数据集一个已注册 ctest**。`checker` 列必须是 `tests/CMakeLists.txt`
   里 `add_test(NAME ...)` 注册过的名字，防止"入库但没人跑"。
4. **完整性锁定**。`sha256` 与 `rows` 由校验器核对：数据被改动必须同时更新
   manifest，改动因此留下可审计记录。

## 目录结构

```
tests/external/
├── README.md            本手册
├── manifest.tsv         数据库清单（每行一个数据集）
├── nikuradse1933/       管道砂粒粗糙度摩阻实验（362 行）
└── ── 其它数据集目录按 <id>/ 存放
```

数据集文件也可以留在既有路径（如 `tests/benchmarks/wasp10bar.tsv`）——
`manifest.tsv` 的 `path` 是相对仓库根的路径，迁移文件只需同步 manifest。

## 清单格式（`manifest.tsv`）

制表符分列，`#` 开头为注释。列定义：

| 列 | 说明 |
|---|---|
| `id` | 唯一数据集 id（小写、无空格） |
| `kind` | `experiment`（实验室测量）或 `field`（现场/中试数据） |
| `path` | 数据文件的仓库相对路径 |
| `rows` | 数据行数（非注释、非空、不含表头） |
| `columns` | 表头列名，逗号分隔，与数据文件表头逐项一致 |
| `delim` | `csv` 或 `tsv` |
| `checker` | 消费该数据集的 ctest 名 |
| `sha256` | 数据文件提交态 sha256 |
| `source` | 出处与获取途径 |
| `license` | 可用性/许可 |

## 校验

```
python3 tests/check_external_database.py [repo_root]
```

校验器（`verify.externalDatabase`）核对：清单语法与字段完整性、id 唯一、
文件存在、sha256 与行数、表头列名与 `columns` 一致、溯源注释块存在且带
获取途径链接（URL/DOI/hdl/CORE/SOAR）、无合成/TODO 占位词、`checker` 已在
`tests/CMakeLists.txt` 注册。任何一项不满足即非零退出并打印具体原因。

## 新增数据集步骤

1. 把逐字转录的数据文件放进 `tests/external/<id>/`（或既有目录），文件头写
   完整溯源注释块（作者/年份/表号/获取 URL 或许可）。
2. 在 `manifest.tsv` 补一行；`sha256` 用
   `python3 -c "import hashlib,sys;print(hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest())" <file>` 计算。
3. 写/复用 checker，在 `tests/CMakeLists.txt` 注册 `verify.<名>`，并把该名字
   填入 `checker` 列。
4. 跑 `python3 tests/check_external_database.py` 与对应 ctest。
5. `CHANGELOG.md` 记一节（含数据数字与已知偏移，如实记录不拟合）。
