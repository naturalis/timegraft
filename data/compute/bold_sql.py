"""SQL for reading a BOLD parquet package in the scripts of #150, with BOLD's missing values as timegraft reads
them (``timegraft.bcdm``): null, empty, and the strings 'None', 'NA' and 'null' in any case."""

MISSING = ("", "none", "na", "null")


def quote(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def present(name: str) -> str:
    """A condition that the column has a value."""
    missing = ", ".join(f"'{m}'" for m in MISSING)
    return f"({quote(name)} IS NOT NULL AND lower(trim(CAST({quote(name)} AS VARCHAR))) NOT IN ({missing}))"


def columns(con, package: str) -> dict:
    """The columns the scripts need, by their names in the BCDM and in older packages."""
    names = {c.lower(): c for c in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{package}')").fetchdf()["column_name"]}
    return {"bin": names.get("bin_uri") or names.get("bin"), "seq": names.get("nuc") or names.get("nucleotides"),
            "genus": names["genus"], "family": names.get("family"),
            "marker": names.get("marker_code") or names.get("markercode")}
