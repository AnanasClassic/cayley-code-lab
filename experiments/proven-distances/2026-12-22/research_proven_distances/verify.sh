#!/bin/sh
# Локальная проверка. Ничего не скачивает и не удаляет.
set -eu
cd -P -- "$(dirname -- "$0")"
mode=${1:-check}
case "$mode" in
  check|quick|tables|full|pdf|inputs) ;;
  *) printf '%s\n' 'Использование: sh verify.sh [check|quick|tables|full|pdf|inputs]' >&2; exit 2;;
esac
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
PY=''
for p in "${SHAD_PYTHON:-}" .work/venv/bin/python .venv/bin/python /opt/homebrew/opt/python@3.12/bin/python3.12 python3.12 python3 python3.11 python3.13 python3.14; do
  if [ -n "$p" ] && "$p" -c 'import sys; sys.exit(0 if __debug__ and sys.version_info >= (3,11) else 1)' 2>/dev/null; then PY=$p; break; fi
done
if [ -z "$PY" ]; then printf '%s\n' 'Нужен Python 3.11 или новее. См. verification/reproducibility.md.' >&2; exit 1; fi
"$PY" -V
case "$mode" in
  check) "$PY" -S scripts/check_release.py; "$PY" -S scripts/working_table.py; exec "$PY" -S scripts/decision_check.py ;;
  inputs) "$PY" scripts/provenance.py; exec "$PY" scripts/required.py ;;
  quick|tables|full) exec "$PY" scripts/reproduce.py "$mode" ;;
  pdf) exec "$PY" scripts/check_pdf.py ;;
esac
