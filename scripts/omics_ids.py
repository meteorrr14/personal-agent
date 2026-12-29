"""供者编号和批次标识。读表时用字符串保留前导零，QC 和空白不参与供者计数。"""


def unit_ids(column):
    """Trim surrounding whitespace without converting numeric IDs or losing leading zeros."""
    values = column.map(lambda value: value.strip() if isinstance(value, str) else value)
    if values.isna().any() or values.astype("string").str.upper().isin(["", "NA", "N/A", "NAN"]).any():
        raise ValueError(f"{column.name} 缺失")
    return values
