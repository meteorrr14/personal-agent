# 稀疏计数与标识

## 传递稀疏矩阵

只交接一个稀疏计数层时，可用 [Matrix Market](https://stat.ethz.ch/R-manual/R-devel/library/Matrix/html/externalFormats.html)。它不保存行列名。下例用两份无表头的文本按原顺序各存一个轴，每行一个 ID。三份文件同批使用。重复基因符号先换成唯一特征 ID，跨捕获条码先补捕获标识。样本表、坐标与其他模态另按键交接。需要保留多个层和图时继续用原对象。

**读取与导出**　准备特征 × 细胞的稀疏表 `matrix.mtx`、`features.txt` 和 `cells.txt`。用 [SciPy 读取](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.mmread.html)，转置为细胞 × 特征。只接收时停在 `assert`。反向交接时用[写出步骤](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.mmwrite.html)，这里 `atac.X` 仍为原始计数。如果原始计数保存在指定层，应取那个层。

```python
from pathlib import Path
import anndata as ad
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import csr_matrix

src = Path("input")
cells = (src / "cells.txt").read_text(encoding="utf-8").splitlines()
features = (src / "features.txt").read_text(encoding="utf-8").splitlines()
x = csr_matrix(mmread(src / "matrix.mtx", spmatrix=True).T)
atac = ad.AnnData(x, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=features))
assert atac.obs_names.is_unique and atac.var_names.is_unique

out = Path("export")
out.mkdir()
mmwrite(out / "matrix.mtx", atac.X.T, symmetry="general")
(out / "cells.txt").write_text("\n".join(atac.obs_names) + "\n", encoding="utf-8")
(out / "features.txt").write_text("\n".join(atac.var_names) + "\n", encoding="utf-8")
```
