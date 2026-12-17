"""Read the two batch output formats without losing duplicate or incomplete pairs."""
import csv
import re


def load(paths, *, stock=False, require_digests=False):
    pairs = {}
    for path in paths:
        with open(path) as f:
            reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
            fields = reader.fieldnames or []
            if not {"region_id", "tissue", "gene", "status"}.issubset(fields):
                raise SystemExit(f"{path}: missing batch header")
            for row in reader:
                where = f"{path}:{reader.line_num}"
                if None in row or None in row.values():
                    raise SystemExit(f"{where}: row length differs from header")
                if stock and row["status"] == "read":
                    continue
                key = row["region_id"], row["tissue"], row["gene"]
                if not all(key) or key in pairs:
                    raise SystemExit(f"{where}: incomplete or duplicate pair {key}")
                if row["status"] == "error":
                    if not row.get("message"):
                        raise SystemExit(f"{where}: missing error message")
                elif row["status"] == "ok":
                    for col in ("nsnps", "H0", "H1", "H2", "H3", "H4", "priors", "n_warnings"):
                        if not row.get(col):
                            raise SystemExit(f"{where}: missing {col}")
                    digest = require_digests or row.get("results_md5") not in ("-", "", "NA", None)
                    for col in ("results_md5", "warnings_md5"):
                        value = row.get(col)
                        needed = digest and (col == "results_md5" or row["n_warnings"] != "0")
                        if needed and not re.fullmatch("[0-9a-f]{32}", value or ""):
                            raise SystemExit(f"{where}: missing or malformed {col}")
                        if not needed and value not in ("-", "", "NA", None):
                            raise SystemExit(f"{where}: unexpected {col}")
                else:
                    raise SystemExit(f"{where}: invalid status")
                pairs[key] = row
    return pairs
