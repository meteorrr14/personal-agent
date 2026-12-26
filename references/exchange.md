# R 与 Python 交接

## 跨语言传稀疏矩阵

只交接一个稀疏计数层时，可用 [Matrix Market](https://stat.ethz.ch/R-manual/R-devel/library/Matrix/html/externalFormats.html)。它不保存行列名。下例用两份无表头的文本按原顺序各存一个轴，每行一个 ID。三份文件同批使用。重复基因符号先换成唯一特征 ID，跨捕获条码先补捕获标识。样本表、坐标与其他模态另按键交接。需要保留多个层和图时继续用原对象。

**R 写出**　取[ATAC 峰计数](modalities.md#独立-scatac)或自己的特征 × 细胞稀疏矩阵 `counts`，使用空的工作位置。

```r
stopifnot(!is.null(rownames(counts)), !is.null(colnames(counts)),
          !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
stopifnot(dir.create("peaks-r"))
Matrix::writeMM(counts, "peaks-r/matrix.mtx")
writeLines(enc2utf8(rownames(counts)), "peaks-r/features.txt", useBytes = TRUE)
writeLines(enc2utf8(colnames(counts)), "peaks-r/cells.txt", useBytes = TRUE)
```

**Python 读取并回传**　在同一工作位置用 [SciPy 读取](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.mmread.html)，转置为细胞 × 特征。只接收时停在 `assert`。反向交接时用[写出步骤](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.mmwrite.html)，这里 `atac.X` 仍为原始计数。如果原始计数保存在指定层，应取那个层。

```python
from pathlib import Path
import anndata as ad
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import csr_matrix

src = Path("peaks-r")
cells = (src / "cells.txt").read_text(encoding="utf-8").splitlines()
features = (src / "features.txt").read_text(encoding="utf-8").splitlines()
x = csr_matrix(mmread(src / "matrix.mtx", spmatrix=True).T)
atac = ad.AnnData(x, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=features))
assert atac.obs_names.is_unique and atac.var_names.is_unique

out = Path("peaks-py")
out.mkdir()
mmwrite(out / "matrix.mtx", atac.X.T, symmetry="general")
(out / "cells.txt").write_text("\n".join(atac.obs_names) + "\n", encoding="utf-8")
(out / "features.txt").write_text("\n".join(atac.var_names) + "\n", encoding="utf-8")
```

**R 读回**　下面的断言用于原样往返。若有意改变了细胞范围或顺序，先按保留的键对齐再比。

```r
back <- as(Matrix::readMM("peaks-py/matrix.mtx"), "CsparseMatrix")
dimnames(back) <- list(readLines("peaks-py/features.txt", encoding = "UTF-8"),
                       readLines("peaks-py/cells.txt", encoding = "UTF-8"))
stopifnot(identical(dimnames(back), dimnames(counts)), Matrix::nnzero(back - counts) == 0)
```
