from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
README = ROOT / "README.md"


def test_what_shipped_this_quarter_section_lists_commands():
    text = README.read_text(encoding="utf-8")
    assert "What shipped this quarter" in text
    section = text.split("What shipped this quarter", 1)[1]
    next_heading = section.find("\n## ")
    if next_heading != -1:
        section = section[:next_heading]
    commands = [
        line for line in section.splitlines()
        if line.strip().startswith("- `lab-tools ")
    ]
    assert len(commands) >= 10
