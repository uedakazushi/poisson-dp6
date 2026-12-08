#!/usr/bin/env python3
"""2026-12-09 / v0.55: search the current research without importing CAS code.

The manuscript is authoritative. JSON files are cross-checked search indices,
not additional proofs. Generic filters never certify membership of a point.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import shlex
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PAPERS = ROOT / "papers"
COMPONENTS = HERE / "component_catalogue.json"
ROUTES = HERE / "classification_routes.json"
TABLE = PAPERS / "sections/product_component_catalogue.tex"
LOCAL_TYPES = ("smooth", "double", "triple", "square_zero_2", "ci_length4")
TRANSVERSE_LENGTH = dict(zip(LOCAL_TYPES, (1, 2, 3, 3, 4)))


def load_index(path, key):
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != 1 or not isinstance(data.get(key), list):
        raise ValueError(f"Unsupported or incomplete index: {path.name}")
    return data, data[key]


def split_tex_list(text):
    """Split the existing display list only at commas outside braces."""
    depth, start, parts = 0, 0, []
    for i, char in enumerate(text):
        if char == "{":
            depth += 1
        elif char == "}":
            depth -= 1
        elif char == "," and depth == 0:
            parts.append(text[start:i].strip())
            start = i+1
    if depth:
        raise ValueError("Unbalanced braces in the manuscript component table")
    parts.append(text[start:].strip())
    return parts


def symbol_key(text):
    return re.sub(r"\s+", "", text.split("=", 1)[0])


def manuscript_components():
    rows = []
    source = TABLE.read_text(encoding="utf-8")
    for match in re.finditer(r"^\$(.+)\$\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\\\\", source, re.M):
        symbols, count, dimension, mixed = match.groups()
        members = split_tex_list(symbols)
        if len(members) != int(count):
            raise ValueError(f"Manuscript row count disagrees: {symbols}")
        rows.extend((symbol_key(s), int(dimension), int(mixed)) for s in members)
    if not rows:
        raise ValueError("No component rows found in the manuscript")
    return rows


def label_index():
    labels, duplicates, sources = {}, [], {}
    for path in sorted(PAPERS.rglob("*.tex")):
        text = path.read_text(encoding="utf-8")
        sources[path] = text
        for label in re.findall(r"\\label\{([^}]+)\}", text):
            if label in labels:
                duplicates.append(label)
            labels[label] = str(path.relative_to(ROOT))
    return labels, duplicates, sources


def commands_for(checkers, groups=()):
    from run_checks import catalogue
    selected = set(checkers)
    rows = []
    for name, group in catalogue().items():
        for command in group["commands"]:
            if name in groups or command[0] in selected:
                rows.append((name, command))
    return rows


def summary(components):
    return {
        "certified_components": len(components),
        "total_status": "lower_bound; global exhaustion is open",
        "dimensions": dict(sorted(Counter(c["dimension"] for c in components).items(), reverse=True)),
        "generic_poisson_ranks": dict(sorted(Counter(c["poisson_rank"] for c in components).items())),
        "generic_local_types": dict(sorted(Counter(c["generic_local_type"] for c in components).items())),
        "transverse_lengths": dict(sorted(Counter(TRANSVERSE_LENGTH[c["generic_local_type"]] for c in components).items())),
    }


def audit_index():
    """Structural consistency only: does not check mathematical proofs."""
    from run_checks import catalogue
    component_data, components = load_index(COMPONENTS, "components")
    _, routes = load_index(ROUTES, "routes")
    groups = catalogue()
    declared = {command[0] for group in groups.values() for command in group["commands"]}
    labels, duplicates, sources = label_index()
    errors = [f"Duplicate TeX label: {label}" for label in duplicates]
    if component_data.get("count_status") != "lower_bound":
        errors.append("Component count must explicitly remain a lower bound")

    def refs(entry):
        for ref in entry.get("proof_refs", []):
            if labels.get(ref.get("label")) != ref.get("path"):
                errors.append(f"{entry['id']}: incorrect proof label/path: {ref}")
        for checker in entry.get("checkers", []):
            if checker not in declared:
                errors.append(f"{entry['id']}: checker lacks a canonical command: {checker}")

    ids = [c["id"] for c in components]
    if len(ids) != len(set(ids)):
        errors.append("Duplicate component ID")
    by_id = {c["id"]: c for c in components}
    for c in components:
        if not re.fullmatch(r"[a-z][a-z0-9_]*", c["id"]):
            errors.append(f"Invalid stable component ID: {c['id']}")
        for key in ("dimension", "poisson_rank", "mixed_rank"):
            if type(c.get(key)) is not int:
                errors.append(f"{c['id']}: {key} is not an integer")
        if c.get("poisson_rank") not in (2, 4) or c.get("mixed_rank") not in range(9):
            errors.append(f"{c['id']}: invalid generic rank")
        if c.get("generic_local_type") not in LOCAL_TYPES:
            errors.append(f"{c['id']}: unknown generic local type")
        if not c.get("proof_refs") or not c.get("checkers"):
            errors.append(f"{c['id']}: missing proof or reproducibility entry")
        if not set(c.get("zero_pure_sides", [])).issubset({"x", "y"}):
            errors.append(f"{c['id']}: invalid zero-pure identity")
        swap = c.get("swap_id")
        if swap is not None:
            other = by_id.get(swap)
            if other is None or other.get("swap_id") != c["id"]:
                errors.append(f"{c['id']}: factor exchange is not an involution")
            elif any(c[k] != other[k] for k in ("dimension", "poisson_rank", "mixed_rank", "generic_local_type")):
                errors.append(f"{c['id']}: exchanged invariants disagree")
            elif {"y" if side == "x" else "x" for side in c.get("zero_pure_sides", [])} != set(other.get("zero_pure_sides", [])):
                errors.append(f"{c['id']}: known zero-pure identities disagree under factor exchange")
        refs(c)
    actual = Counter((symbol_key(c["symbol_tex"]), c["dimension"], c["mixed_rank"]) for c in components)
    expected = Counter(manuscript_components())
    if actual != expected:
        errors.append(f"Catalogue/manuscript disagreement: missing={list((expected-actual).elements())}; extra={list((actual-expected).elements())}")

    route_ids = [r["id"] for r in routes]
    if len(route_ids) != len(set(route_ids)):
        errors.append("Duplicate classification route ID")
    route_map = {r["id"]: r for r in routes}
    for r in routes:
        refs(r)
        if r.get("status") not in ("exhausted", "partial", "open"):
            errors.append(f"{r['id']}: unknown exhaustion status")
        for group in r.get("groups", []):
            if group not in groups:
                errors.append(f"{r['id']}: unknown checker group: {group}")
        for dependency in r.get("depends_on", []):
            if dependency not in route_map:
                errors.append(f"{r['id']}: missing dependency: {dependency}")
        note = r.get("note")
        if note:
            path = ROOT / note["path"]
            if not path.is_file():
                errors.append(f"{r['id']}: missing note: {note['path']}")
            elif note.get("anchor") and f'id="{note["anchor"]}"' not in path.read_text(encoding="utf-8"):
                errors.append(f"{r['id']}: missing explicit note anchor: {note['anchor']}")
    def visit(name, stack):
        if name in stack:
            errors.append("Curated proof dependency cycle: " + " -> ".join([*stack, name]))
            return
        for dep in route_map.get(name, {}).get("depends_on", []):
            visit(dep, [*stack, name])
    for name in route_ids:
        visit(name, [])

    citations = set()
    bib = (PAPERS / "references.bib").read_text(encoding="utf-8")
    bibkeys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)", bib))
    for path, text in sources.items():
        for group in re.findall(r"\\(?:eqref|ref|autoref|cref|Cref)\{([^}]+)\}", text):
            for label in group.split(","):
                if label.strip() not in labels:
                    errors.append(f"{path.name}: missing TeX reference: {label}")
        for target in re.findall(r"\\(?:input|include)\{([^}]+)\}", text):
            target = target if Path(target).suffix else target + ".tex"
            if not (PAPERS / target).is_file() and not (path.parent / target).is_file():
                errors.append(f"{path.name}: missing TeX input: {target}")
        for group in re.findall(r"\\cite\w*\*?(?:\[[^\]]*\])*\{([^}]+)\}", text):
            citations.update(key.strip() for key in group.split(","))
    errors.extend(f"Missing bibliography key: {key}" for key in sorted(citations-bibkeys))
    markdowns = [*ROOT.glob("*.md"), *ROOT.glob("notes/*.md"), PAPERS / "README.md", HERE / "README.md"]
    for path in markdowns:
        for target in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
            if "://" not in target and not target.startswith("#"):
                if not (path.parent / target.split("#", 1)[0]).exists():
                    errors.append(f"{path.relative_to(ROOT)}: broken local link: {target}")
    print(f"Research index: {len(components)} components; {len(routes)} classification routes.")
    print(f"Manuscript references: {len(sources)} TeX files; {len(labels)} labels; {len(citations)} used citation keys.")
    for error in errors:
        print("ERROR:", error, file=sys.stderr)
    if errors:
        return 1
    print("PASS: manuscript table, catalogue fields, exchanges, proof/checker links, curated dependencies and references.")
    print("This is a static consistency audit, not mathematical re-verification or a formal proof.")
    return 0


def show_details(entry):
    print(json.dumps(entry, ensure_ascii=False, indent=2))
    commands = commands_for(entry.get("checkers", []))
    if commands:
        print("\nCanonical commands (not executed):")
        for group, command in commands:
            print(f"  [{group}] " + shlex.join(["python", *command]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command")
    sub.add_parser("summary", help="current component counts, computed from the index")
    comp = sub.add_parser("components", help="search GENERIC component invariants, not point membership")
    comp.add_argument("--dimension", type=int)
    comp.add_argument("--poisson-rank", type=int, choices=(2, 4))
    comp.add_argument("--mixed-rank", type=int, choices=range(9))
    comp.add_argument("--local-type", choices=LOCAL_TYPES)
    comp.add_argument("--json", action="store_true")
    one = sub.add_parser("component", help="one stable component ID, sources and canonical commands")
    one.add_argument("id")
    routes = sub.add_parser("routes", help="exhausted, partial and open domains")
    routes.add_argument("--status", choices=("exhausted", "partial", "open"))
    routes.add_argument("--json", action="store_true")
    route = sub.add_parser("route", help="hypotheses, implication dependencies and next input")
    route.add_argument("id")
    route.add_argument("--commands", action="store_true", help="print the explicit checkers or, if absent, recommended groups")
    proof = sub.add_parser("proof", help="locate a stable TeX label and its indexed users")
    proof.add_argument("label")
    sub.add_parser("audit", help="static consistency only, without SymPy or checker imports")
    args = parser.parse_args()
    try:
        if args.command == "audit":
            return audit_index()
        _, components = load_index(COMPONENTS, "components")
        _, routes = load_index(ROUTES, "routes")
        if args.command in (None, "summary"):
            print(json.dumps(summary(components), ensure_ascii=False, indent=2))
        elif args.command == "components":
            filters = {"dimension": args.dimension, "poisson_rank": args.poisson_rank,
                       "mixed_rank": args.mixed_rank, "generic_local_type": args.local_type}
            selected = [c for c in components if all(value is None or c[key] == value for key, value in filters.items())]
            if args.json:
                print(json.dumps(selected, ensure_ascii=False, indent=2))
            else:
                print("Generic component data; matching these invariants does not prove point membership.")
                for c in selected:
                    print(f"{c['id']:26} dim={c['dimension']:2} rank={c['poisson_rank']} mixed={c['mixed_rank']} {c['generic_local_type']:14} {c['symbol_tex']}")
                print(f"{len(selected)} certified components selected; the global list is a lower bound.")
        elif args.command in ("component", "route"):
            entries = components if args.command == "component" else routes
            matches = [entry for entry in entries if entry["id"] == args.id]
            if not matches:
                raise ValueError(f"Unknown {args.command} ID: {args.id}")
            entry = matches[0]
            if args.command == "route" and args.commands:
                checks = entry.get("checkers", [])
                for group, command in commands_for(checks, () if checks else entry.get("groups", [])):
                    print(f"[{group}] " + shlex.join(["python", *command]))
                print("Commands are pointers to existing checks; no checker was executed.")
            else:
                show_details(entry)
        elif args.command == "routes":
            selected = [r for r in routes if args.status is None or r["status"] == args.status]
            if args.json:
                print(json.dumps(selected, ensure_ascii=False, indent=2))
            else:
                for r in selected:
                    print(f"{r['id']:28} {r['status']:9} {r['title']}")
        elif args.command == "proof":
            labels, _, _ = label_index()
            if args.label not in labels:
                raise ValueError(f"Unknown TeX label: {args.label}")
            print(labels[args.label])
            for kind, entries in (("component", components), ("route", routes)):
                users = [e["id"] for e in entries if any(r["label"] == args.label for r in e.get("proof_refs", []))]
                print(f"Indexed {kind} users: " + (", ".join(users) or "(none)"))
            print("Indexed dependencies are curated navigation, not a complete formal proof graph.")
        return 0
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
