"""Word pass for the clone-study report: update fields (contents, page numbers), save, and
export a PDF, by driving the Windows Word install through PowerShell COM from WSL.

The commands are passed inline with -Command, so no script file and no execution-policy
change are needed."""
from __future__ import annotations

import subprocess
from pathlib import Path

PS = "/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe"

COMMAND = (
    "$ErrorActionPreference='Stop'; "
    "$w=New-Object -ComObject Word.Application; $w.Visible=$false; $w.DisplayAlerts=0; "
    "try {{ $d=$w.Documents.Open('{docx}', $false, $false); "
    "$d.Fields.Update() | Out-Null; "
    "foreach ($t in $d.TablesOfContents) {{ $t.Update() | Out-Null }}; "
    "$d.Save(); $d.ExportAsFixedFormat('{pdf}', 17); $d.Close($false); "
    "Write-Output 'WORD OK' }} finally {{ $w.Quit() }}"
)


def _win(p: Path) -> str:
    return subprocess.run(["wslpath", "-w", str(Path(p).resolve())], capture_output=True,
                          text=True, check=True).stdout.strip()


def update_and_export(docx: Path, pdf: Path | None = None, timeout: int = 600) -> Path:
    docx = Path(docx)
    pdf = Path(pdf) if pdf else docx.with_suffix(".pdf")
    if pdf.exists():
        pdf.unlink()
    cmd = COMMAND.format(docx=_win(docx).replace("'", "''"),
                         pdf=(_win(pdf.parent) + "\\" + pdf.name).replace("'", "''"))
    r = subprocess.run([PS, "-NoProfile", "-NonInteractive", "-Command", cmd],
                       capture_output=True, text=True, timeout=timeout)
    if "WORD OK" not in r.stdout or not pdf.exists():
        raise RuntimeError(f"Word export failed (exit {r.returncode}): {r.stdout[-800:]} {r.stderr[-800:]}")
    return pdf
