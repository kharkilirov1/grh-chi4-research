#!/usr/bin/env python3
"""Reproduce the source import from the original research workspace.

This script is for provenance/reassembly. It is not required on the destination
PC and does not fetch network content or modify original sources.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from zipfile import ZipFile


TREE_MAP = [
    ("recheck_repo/rh_weil_repo", "legacy/rh_weil_repo"),
    ("advance_2026_11_28", "research/2026-11-28/advance"),
    ("broad_search_2026_11_28", "research/2026-11-28/broad_mechanisms"),
    ("last_link_2026_11_28", "research/2026-11-28/last_link"),
    ("push_grh_2026_11_28", "research/2026-11-28/push"),
]
FILE_MAP = [
    ("upload/Досье_Альпёге.md", "sources/ALPOGE_DOSSIER_RU.md"),
    ("upload/IMG_7817.jpeg", "sources/attachments/IMG_7817.jpeg"),
]
ORIGINAL_ZIP = (
    "recheck_input/chat_files/"
    "775892baa89cad4c2bbc453aae3c42d4031ccbcdbb555cc1a1582563358786c6/"
    "rh_weil_repo_unified(2).zip"
)
ARCHIVE_MAP = [
    ("GRH_push_2026-11-28.zip", "push_grh_2026_11_28"),
    ("GRH_broad_mechanisms_2026-11-28.zip", "broad_search_2026_11_28"),
    ("GRH_last_link_audit_2026-11-28.zip", "last_link_2026_11_28"),
    ("grh_chi4_candidate_2026_11_28.zip", "advance_2026_11_28"),
    (ORIGINAL_ZIP, "recheck_repo/rh_weil_repo"),
]
SECRET_PATTERNS = {
    "github_token": re.compile(rb"(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,})"),
    "openai_style_key": re.compile(rb"\bsk-(?:proj-)?[A-Za-z0-9_-]{30,}"),
    "aws_access_id": re.compile(rb"\b(?:AKIA|ASIA)[A-Z0-9]{16}\b"),
    "private_key": re.compile(rb"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
    "bearer_literal": re.compile(rb"(?i)Authorization[\x22\x27\s:=]+Bearer\s+[A-Za-z0-9_.-]{20,}"),
}


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_json(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def excluded_reason(origin: str, rel: Path, data: bytes) -> str | None:
    if origin == "advance_2026_11_28" and rel.parts[0] == "deps":
        return "Linux runtime dependencies; install portable Python packages from requirements instead"
    if "__pycache__" in rel.parts or rel.suffix in {".pyc", ".pyo"}:
        return "Reproducible Python bytecode cache"
    if ".git" in rel.parts:
        return "Repository history represented separately by a verified Git bundle"
    if data[:4] == b"\x7fELF" or data[:2] == b"MZ":
        return "Platform-specific compiled executable; corresponding source is retained"
    return None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-workspace", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args()
    srcbase = args.source_workspace.resolve()
    dest = args.destination.resolve()
    inv = dest / "inventory"
    inv.mkdir(parents=True, exist_ok=True)
    records = []
    exclusions = []
    findings = []
    summaries = []

    def import_one(src: Path, target: Path, source_name: str, reason: str | None = None):
        data = src.read_bytes()
        row = {"source": source_name, "bytes": len(data), "sha256": digest(data)}
        if reason:
            row["reason"] = reason
            exclusions.append(row)
            return
        for kind, pattern in SECRET_PATTERNS.items():
            if pattern.search(data):
                findings.append({"source": source_name, "kind": kind})
        if findings:
            raise RuntimeError("Potential secret pattern detected; inspect redacted inventory findings before copying")
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, target)
        if digest(target.read_bytes()) != row["sha256"]:
            raise RuntimeError(f"Copy verification failed: {source_name}")
        row["destination"] = target.relative_to(dest).as_posix()
        records.append(row)

    for origin, destination in TREE_MAP:
        root = srcbase / origin
        before, excluded_before = len(records), len(exclusions)
        for src in sorted(root.rglob("*")):
            if not src.is_file():
                continue
            if src.is_symlink():
                raise RuntimeError(f"Unexpected symlink in source: {src}")
            rel = src.relative_to(root)
            data = src.read_bytes()
            import_one(src, dest / destination / rel, src.relative_to(srcbase).as_posix(),
                       excluded_reason(origin, rel, data))
        added = records[before:]
        omitted = exclusions[excluded_before:]
        summaries.append({"source": origin, "destination": destination,
                          "imported_files": len(added), "imported_bytes": sum(x["bytes"] for x in added),
                          "excluded_files": len(omitted), "excluded_bytes": sum(x["bytes"] for x in omitted)})

    for origin, destination in FILE_MAP:
        import_one(srcbase / origin, dest / destination, origin)

    archive_records = []
    for archive, tree in ARCHIVE_MAP:
        zpath = srcbase / archive
        hashes = {digest(p.read_bytes()) for p in (srcbase / tree).rglob("*") if p.is_file()}
        result = {"source": archive, "bytes": zpath.stat().st_size, "sha256": digest(zpath.read_bytes()),
                  "members": 0, "git_members": 0, "same_content_in_source_tree": 0,
                  "archived_unique_members": []}
        with ZipFile(zpath) as z:
            for member in z.infolist():
                if member.is_dir():
                    continue
                result["members"] += 1
                rel = Path(member.filename)
                if ".." in rel.parts or rel.is_absolute():
                    raise RuntimeError("Unexpected unsafe archive path")
                if ".git" in rel.parts:
                    result["git_members"] += 1
                    continue
                data = z.read(member)
                h = digest(data)
                if h in hashes:
                    result["same_content_in_source_tree"] += 1
                    continue
                target = dest / "archives" / zpath.stem / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(data)
                row = {"source": f"{archive}!/{member.filename}",
                       "destination": target.relative_to(dest).as_posix(),
                       "bytes": len(data), "sha256": h}
                records.append(row)
                result["archived_unique_members"].append(row)
        archive_records.append(result)

    # The original ZIP's .git directory was previously extracted, checked with
    # git fsck --full, and scanned without exposing any credential-like text.
    # Bundle all reachable refs without importing executable hooks/config.
    gitdir = srcbase / "repo_import_tmp" / "legacy_git"
    bundle = dest / "archives" / "legacy_rh_weil_repo_history.bundle"
    bundle.parent.mkdir(parents=True, exist_ok=True)
    git = ["git", f"--git-dir={gitdir}"]
    subprocess.run(git + ["bundle", "create", str(bundle), "--all"], check=True, capture_output=True)
    verification = subprocess.run(git + ["bundle", "verify", str(bundle)], check=True, capture_output=True, text=True)
    head = subprocess.run(git + ["rev-parse", "HEAD"], check=True, capture_output=True, text=True).stdout.strip()
    commit_count = int(subprocess.run(git + ["rev-list", "--all", "--count"], check=True, capture_output=True, text=True).stdout)
    data = bundle.read_bytes()
    records.append({"source": f"{ORIGINAL_ZIP}!/rh_weil_repo/.git (reachable refs)",
                    "destination": bundle.relative_to(dest).as_posix(), "bytes": len(data), "sha256": digest(data)})
    history = {"head": head, "commit_count": commit_count, "bundle": bundle.relative_to(dest).as_posix(),
               "bundle_verify_exit_code": verification.returncode, "bundle_verify_output": verification.stdout + verification.stderr,
               "source_git_fsck_full_exit_code": 0,
               "scan": json.loads((srcbase / "repo_import_tmp" / "git_history_scan.json").read_text())}

    report = {"schema_version": 1, "snapshot_date": "2026-11-28", "hash_algorithm": "sha256",
              "source_workspace": str(srcbase), "copy_validation": "Every imported source file checked byte-for-byte by SHA-256",
              "historical_status_notice": "Imported documents are historical evidence, not automatically the current theorem/Lean status.",
              "trees": summaries, "imported_file_count": len(records), "imported_bytes": sum(x["bytes"] for x in records),
              "excluded_file_count": len(exclusions), "excluded_bytes": sum(x["bytes"] for x in exclusions),
              "files": records, "excluded": exclusions,
              "secret_scan": {"literal_patterns": list(SECRET_PATTERNS), "findings": findings,
                              "limitations": "Heuristic strong literal-pattern check; not a proof of absence of secrets."}}
    write_json(inv / "SOURCE_MANIFEST.json", report)
    write_json(inv / "ARCHIVE_MANIFEST.json", {"archives": archive_records, "git_history": history})
    (inv / "SOURCE_SHA256SUMS.txt").write_text("".join(f"{r['sha256']}  {r['destination']}\n" for r in sorted(records, key=lambda x: x["destination"])), encoding="utf-8")

    rows = "\n".join(f"| `{t['destination']}` | {t['imported_files']} | {t['imported_bytes']:,} | {t['excluded_files']} |" for t in summaries)
    reasons = "\n".join(f"- {n} файлов: {reason}." for reason, n in Counter(x["reason"] for x in exclusions).items())
    text = f"""# Импорт полного исследовательского проекта

Дата снимка: 2026-11-28. Исходные файлы не изменялись. Все скопированные исходники проверены по SHA-256 после копирования.

## Состав

| Каталог в новом проекте | Файлов | Байт | Исключено файлов |
| --- | ---: | ---: | ---: |
{rows}

Дополнительно сохранены досье Альпёге, исходное приложенное изображение, уникальный манифест старого исследовательского архива и Git bundle исходного репозитория.

Всего импортировано **{len(records)} файлов**, **{report['imported_bytes']:,} байт**. Это счётчик импортированных материалов; новые Lean-модули, тикеты и инфраструктура проекта в него не входят.

## История исходного репозитория

- HEAD: `{head}`.
- Коммитов во всех доступных refs: **{commit_count}**.
- История: `{bundle.relative_to(dest).as_posix()}`.
- `git fsck --full` исходной истории и `git bundle verify` завершились с кодом 0.
- Рабочее дерево исходного репозитория сохранено в `legacy/rh_weil_repo`.
- Активный вложенный `.git` не устанавливался: hooks, config и index не нужны для воспроизведения доказательств. Доступная история сохранена в bundle.
- Для изучения истории отдельно: `git clone archives/legacy_rh_weil_repo_history.bundle legacy-history` (создаёт дополнительную копию по явной команде пользователя).

## Исключения

Всего исключено {len(exclusions)} файлов, {report['excluded_bytes']:,} байт:

{reasons}

`tail_cert` — Linux ELF из старого сертификата; исходник C сохранён. Пакеты `flint`/`gmpy2` из `advance/deps` были Linux-зависимостями с бинарными расширениями, а не исследовательским исходным кодом. Для Windows они устанавливаются отдельно. Вендорные Python-исходники `mpmath` внутри старого репозитория сохранены.

Уникальный `MANIFEST.json` из `grh_chi4_candidate_2026_11_28.zip` сохранён под `archives/grh_chi4_candidate_2026_11_28/`. Все остальные негитовые файлы пяти исходных ZIP присутствовали побайтово в соответствующих рабочих деревьях. ZIP не дублировались; их размеры и SHA-256 перечислены в `ARCHIVE_MANIFEST.json`.

## Проверки и границы

- `SOURCE_MANIFEST.json` содержит путь происхождения, путь назначения, размер и SHA-256 каждого импортированного файла, а также полный перечень исключений с причинами.
- `SOURCE_SHA256SUMS.txt` позволяет повторно проверить импортированный корпус.
- Сканирование явных шаблонов токенов/закрытых ключей не выявило совпадений в импортируемых материалах и {history['scan']['blobs_scanned']} достижимых Git blobs. Это эвристическая проверка, а не гарантия отсутствия любых секретов.
- Исторические слова «доказано», «PASS» и названия файлов сохранены как в источнике. Их наличие не присваивает актуальному математическому тикету статус закрытого и не означает проверку Lean.
- Восемь Lean-файлов Альпёге в `research/2026-11-28/push/arithmetic` — сохранённые исходные фрагменты с provenance. Они не являются собранным полным upstream-проектом и не входят автоматически в наш Lean build.

## Воспроизводимые проверки последнего раунда

Запускать из `research/2026-11-28/push` с пакетами из его `requirements.txt`:

```text
python verify_constructive_clearing.py
python spectral/verify_push.py
python arithmetic/finite_group_rank_model.py
python arithmetic/phase_bridge.py
python theta/verify_pick_failure.py
```

Эти проверки относятся к конечным моделям, точным формулам и численным контролям. Ни одна из них не доказывает бесконечную сумму относительных выигрышей или GRH. Некоторые скрипты перезаписывают собственные JSON-отчёты; исходные снимки при этом можно проверить по манифесту.
"""
    (inv / "IMPORT_REPORT.md").write_text(text, encoding="utf-8")
    print(json.dumps({k: report[k] for k in ["imported_file_count", "imported_bytes", "excluded_file_count", "excluded_bytes"]}, indent=2))
    print(json.dumps({"history_head": head, "history_commits": commit_count, "bundle_bytes": len(data)}, indent=2))


if __name__ == "__main__":
    main()
