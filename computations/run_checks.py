#!/usr/bin/env python3
"""2026-12-08 / v0.43: select and audit the mathematical checks.

The command catalogue lives in computations/README.md.  This launcher uses
only the standard library.  Listing, dry runs, dependency queries and audits
parse source files with ast; they never import a mathematical checker.
No group is run unless it is named explicitly.  There is no implicit all run.
"""
import argparse
import ast
from collections import defaultdict
import hashlib
from pathlib import Path
import re
import shlex
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
GUIDE = HERE / "README.md"
CUBE_INPUT = "/path/to/nc-birat-3folds"


def catalogue():
    groups = {}
    current = None
    for line in GUIDE.read_text(encoding="utf-8").splitlines():
        heading = re.fullmatch(r"### ([a-z_]+) / (.+)", line)
        if heading:
            current = heading.group(1)
            if current in groups:
                raise ValueError(f"Duplicate group heading: {current}")
            groups[current] = {"title": heading.group(2), "commands": []}
        row = re.match(r"\| `python ([^`]+)` \|", line)
        if row:
            if current is None:
                raise ValueError("Command outside a named group in README.md")
            command = shlex.split(row.group(1))
            path = Path(command[0])
            if (path.parent != Path("computations") or
                    not re.fullmatch(r"check_[a-z0-9_]+\.py", path.name)):
                raise ValueError(f"Unexpected checker path: {path}")
            groups[current]["commands"].append(command)
    if not groups or any(not group["commands"] for group in groups.values()):
        raise ValueError("Missing or empty command group in README.md")
    return groups


def source_index():
    """Static imports and CLI declarations; no module execution."""
    paths = sorted(HERE.glob("check_*.py"))
    names = {path.stem for path in paths}
    result = {}
    for path in paths:
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(path))
        local, external, options, cli = set(), set(), {}, []
        for node in ast.walk(tree):
            modules = []
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                modules = [node.module]
            for module in modules:
                first = module.split(".")[0]
                (local if first in names else external).add(first)
            if (isinstance(node, ast.Call) and
                    isinstance(node.func, ast.Attribute) and
                    node.func.attr == "add_argument"):
                values = {}
                for keyword in node.keywords:
                    try:
                        values[keyword.arg] = ast.literal_eval(keyword.value)
                    except (ValueError, TypeError):
                        if keyword.arg == "type" and isinstance(keyword.value, ast.Name):
                            values["type"] = keyword.value.id
                for argument in node.args:
                    if isinstance(argument, ast.Constant) and isinstance(argument.value, str):
                        if argument.value.startswith("--"):
                            options[argument.value] = values
                cli.append(" ".join(ast.get_source_segment(source, node).split()))
            # One older checker deliberately uses a singular manual flag.
            if isinstance(node, ast.Compare) and "sys.argv" in ast.unparse(node):
                for value in ast.walk(node):
                    if (isinstance(value, ast.Constant) and isinstance(value.value, str)
                            and value.value.startswith("--")):
                        options[value.value] = {"action": "store_true"}
                        cli.append(ast.unparse(node))
        result[path.stem] = {
            "path": path, "local": local, "external": external,
            "options": options, "cli": cli,
            "digest": hashlib.sha256(source.encode("utf-8")).hexdigest(),
        }
    return result


def closure(name, index, field="local"):
    reached = set()
    todo = list(index[name][field])
    while todo:
        item = todo.pop()
        if item not in reached:
            reached.add(item)
            todo.extend(index[item][field])
    return reached


def dependency_report(name, index):
    name = Path(name).stem
    if name not in index:
        raise ValueError(f"Unknown checker: {name}")
    direct = sorted(index[name]["local"])
    total = sorted(closure(name, index))
    users = sorted(n for n, data in index.items() if name in data["local"])
    affected = sorted(n for n in index if name in closure(n, index))
    print(f"{name}.py")
    for label, values in (("Direct imports", direct), ("All local dependencies", total),
                          ("Direct users", users), ("All affected checkers", affected)):
        print(f"{label} ({len(values)}):")
        print("\n".join(f"  {item}.py" for item in values) or "  (none)")
    packages = set().union(*(index[n]["external"] for n in [name, *total]))
    print("SymPy required by local dependency graph:", "yes" if "sympy" in packages else "no")
    print("CLI declarations:")
    print("\n".join(f"  {line}" for line in index[name]["cli"]) or
          "  No declared options; run the documented command directly.")
    if name == "check_cube_certificates":
        print("External input: nc-birat-3folds at its explicitly pinned commit.")


def audit(groups):
    index = source_index()
    errors, declared = [], set()
    commands = [command for group in groups.values() for command in group["commands"]]
    seen = set()
    for command in commands:
        name = Path(command[0]).stem
        declared.add(name)
        if tuple(command) in seen:
            errors.append(f"Duplicate command: {shlex.join(command)}")
        seen.add(tuple(command))
        if name not in index:
            errors.append(f"Missing script: {command[0]}")
            continue
        options = index[name]["options"]
        for i, token in enumerate(command[1:], start=1):
            if not token.startswith("--"):
                continue
            if token not in options:
                errors.append(f"Undeclared exact CLI option: {name}.py {token}")
                continue
            declaration = options[token]
            if declaration.get("action") == "store_true":
                continue
            if i+1 >= len(command) or command[i+1].startswith("--"):
                errors.append(f"Missing option value: {name}.py {token}")
                continue
            value = command[i+1]
            if declaration.get("type") == "int":
                try:
                    value = int(value)
                except ValueError:
                    errors.append(f"Not an integer: {name}.py {token} {value}")
            if "choices" in declaration and value not in declaration["choices"]:
                errors.append(f"Invalid choice: {name}.py {token} {value}")
    for name in sorted(set(index)-declared):
        errors.append(f"Checker absent from catalogue: {name}.py")
    for name in index:
        for module in index[name]["external"]:
            if module.startswith("check_"):
                errors.append(f"Missing local import: {name}.py -> {module}.py")
        if name in closure(name, index):
            errors.append(f"Local import cycle through {name}.py")
    for target in re.findall(r"\]\(([^)]+)\)", GUIDE.read_text(encoding="utf-8")):
        if "://" not in target and not target.startswith("#"):
            if not (HERE / target.split("#", 1)[0]).exists():
                errors.append(f"Broken local documentation link: {target}")
    hashes = defaultdict(list)
    for name, data in index.items():
        hashes[data["digest"]].append(name)
    duplicates = [names for names in hashes.values() if len(names) > 1]
    shared = {dependency for data in index.values() for dependency in data["local"]}
    edges = sum(len(data["local"]) for data in index.values())
    print(f"Static audit: {len(index)} checkers; {len(commands)} commands; {len(groups)} groups.")
    print(f"Roles: {len(shared)} checker/shared modules; {len(index)-len(shared)} standalone checkers.")
    print(f"Local import edges: {edges}; byte-identical file groups: {len(duplicates)}.")
    for names in duplicates:
        print("Review identical files:", ", ".join(names))
    for error in errors:
        print("ERROR:", error, file=sys.stderr)
    if errors:
        return 1
    print("PASS: syntax, command coverage, declared CLI, imports and local documentation links.")
    print("No mathematical module was imported; no mathematical checker was executed.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("groups", nargs="*", help="explicitly selected group names")
    parser.add_argument("--list", action="store_true", help="list groups; with names, list their commands")
    parser.add_argument("--dry-run", action="store_true", help="display selected commands without running them")
    parser.add_argument("--audit", action="store_true", help="static structure audit only; imports no checkers")
    parser.add_argument("--deps", metavar="CHECKER", help="show static dependencies, users and CLI declarations")
    parser.add_argument("--cube-repo", type=Path, help="external checkout at the cube checker's pinned commit")
    args = parser.parse_args()
    try:
        groups = catalogue()
        unknown = sorted(set(args.groups)-set(groups))
        if unknown:
            raise ValueError("Unknown groups: "+", ".join(unknown))
        if args.audit:
            if args.groups or args.deps or args.dry_run or args.list:
                raise ValueError("Use --audit by itself; it only audits structure.")
            return audit(groups)
        if args.deps:
            if args.groups or args.dry_run or args.list:
                raise ValueError("Use --deps CHECKER by itself.")
            dependency_report(args.deps, source_index())
            return 0
        if args.list and not args.groups:
            for name, group in groups.items():
                print(f"{name:18} {len(group['commands']):3} commands  {group['title']}")
            return 0
        if not args.groups:
            if args.dry_run:
                raise ValueError("Choose one or more group names for --dry-run.")
            parser.print_help()
            print("\nNo checks run. Use --list to select a group.")
            return 0
        names = list(dict.fromkeys(args.groups))
        if "cube" in names and not args.cube_repo and not (args.dry_run or args.list):
            raise ValueError("cube requires --cube-repo PATH at the explicitly pinned commit.")
        for name in names:
            print(f"[{name}] {groups[name]['title']}", flush=True)
            for entry in groups[name]["commands"]:
                command = [str(args.cube_repo.resolve()) if token == CUBE_INPUT and args.cube_repo
                           else token for token in entry]
                print("  "+shlex.join(["python", *command]), flush=True)
                if args.dry_run or args.list:
                    continue
                started = time.monotonic()
                result = subprocess.run([sys.executable, *command], cwd=ROOT)
                elapsed = time.monotonic()-started
                print(f"  {'PASS' if result.returncode == 0 else 'FAIL'} ({elapsed:.2f}s)", flush=True)
                if result.returncode:
                    return result.returncode if result.returncode > 0 else 128-result.returncode
        return 0
    except (ValueError, OSError, SyntaxError) as error:
        parser.error(str(error))
    except KeyboardInterrupt:
        print("\nStopped the selected checks.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
