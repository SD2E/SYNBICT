import re

GFF_COLUMNS = ["seqid", "source", "type", "start", "end",
               "score", "strand", "phase", "attributes"]

TABLE_COLUMNS = GFF_COLUMNS + ["gene", "product", "locus_tag", "ID", "protein_name", "custom_db",
                               "query_index", "identity_pct", "protein_id"]


class ProkkaTable:
    """The parsed Prokka result: a list of row dicts that also answers
    ``table['column']`` (the column as a list) and ``table['column'] = values``.

    Replaces the pandas DataFrame this used to be, which cost ~40 MB of import
    for every SYNBICT run. Iterating yields the rows in order; a missing value
    is None.
    """

    def __init__(self, rows):
        self.rows = rows

    def __len__(self):
        return len(self.rows)

    def __iter__(self):
        return iter(self.rows)

    def __getitem__(self, column):
        return [row.get(column) for row in self.rows]

    def __setitem__(self, column, values):
        values = list(values)
        if len(values) != len(self.rows):
            raise ValueError(f'{len(values)} values for {len(self.rows)} rows')
        for row, value in zip(self.rows, values):
            row[column] = value


def _gff_value(text):
    # read_csv parsed the numeric GFF columns as integers
    try:
        return int(text)
    except ValueError:
        return text


class ProkkaParser:
    def __init__(self, gff_path, blast_path):
        self.gff_path = gff_path
        self.blast_path = blast_path

    def parse_gff_and_blast(self):
        """Join each CDS in Prokka's GFF to its BLASTP hits (CDS order = BLASTP
        query number), keeping CDS without a hit, then append the non-CDS
        features. Returns a ProkkaTable."""
        cds_rows, other_rows = [], []
        with open(self.gff_path) as f:
            for line in f:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                fields += [None] * (len(GFF_COLUMNS) - len(fields))
                row = {name: (_gff_value(value) if name in ("start", "end") and value is not None else value)
                       for name, value in zip(GFF_COLUMNS, fields)}

                # Pull common fields from the attributes string
                row["gene"] = self.get_attr(row["attributes"], "gene")
                row["product"] = self.get_attr(row["attributes"], "product")
                row["locus_tag"] = self.get_attr(row["attributes"], "locus_tag")
                row["ID"] = self.get_attr(row["attributes"], "ID")

                ab = self.get_attr(row["attributes"], "database_protein.fasta")
                row["protein_name"] = ab.split(":")[4] if isinstance(ab, str) else ""
                row["custom_db"] = ab.split(":")[3] if isinstance(ab, str) else ""

                (cds_rows if row["type"] == "CDS" else other_rows).append(row)

        hits_by_query = {}
        for hit in self.parse_blast_hits():
            hits_by_query.setdefault(hit["query_index"], []).append(hit)

        rows = []
        for query_index, cds in enumerate(cds_rows):
            cds["query_index"] = query_index
            for hit in hits_by_query.get(query_index, [None]):
                row = dict(cds)
                row["identity_pct"] = hit["identity_pct"] if hit else None
                row["protein_id"] = hit["protein_id"] if hit else None
                rows.append(row)
        for row in other_rows:
            row.update(query_index=None, identity_pct=None, protein_id=None)
            rows.append(row)

        # The pandas version always produced identity_pct as a float column
        # (93.0, missing = NaN): concatenating the non-CDS rows upcast it even
        # when there were none. The number is written into variant
        # descriptions ("93.0% identical"), so keep it a float, NaN if missing.
        for row in rows:
            row["identity_pct"] = float("nan") if row["identity_pct"] is None else float(row["identity_pct"])

        return ProkkaTable(rows)

    def get_attr(self, attr_str, key):
        if attr_str is None:
            return None
        for item in str(attr_str).split(";"):
            if item.startswith(key + "=") or key in item:
                return item.split("=", 1)[1]
        return None

    def parse_blast_hits(self):
        """
        Parse BLASTP text output into a list of dicts with
            query_index  : int  (0-based query number)
            identity_pct : int  (percentage identity)
            protein_id   : str  (FASTA header ID)
        """
        rows = []

        with open(self.blast_path, "r") as f:
            lines = f.readlines()

        current_query = None
        current_header = None
        collecting_header = False

        for line in lines:
            line = line.rstrip()

            if line.startswith("Query="):
                q = line.split("=", 1)[1].strip()
                current_query = int(q) - 1 if q.isdigit() else None
                current_header = None
                collecting_header = False
                continue

            if line.startswith(">"):
                current_header = line[1:].strip()
                collecting_header = True
                continue

            if collecting_header:
                if line.startswith("Length="):
                    collecting_header = False
                elif line.strip():
                    current_header += " " + line.strip()
                continue

            if "Identities =" in line and current_header is not None and current_query is not None:
                match = re.search(r"\((\d+)%\)", line)
                if match:
                    rows.append({
                        "query_index": current_query,
                        "identity_pct": int(match.group(1)),
                        "protein_id": current_header.split(" ")[0],
                    })
                    current_header = None

        return rows
