# Proposed items (awaiting promotion)

# scripts/replenish.py appends conforming proposals here and promotes them
# automatically with scripts/backlog.py:promote_safe().
- [ ] `restriction-overhang-sequence` Report actual overhang sequences in restriction digests. Acceptance: an EcoRI digest fragment reports `AATT` as its 5' overhang, with a test. Demo: `lab-tools restriction digest --sequence GAATTCAAAGAATTC --enzymes EcoRI`. Files: lab_tools/molecular/restriction/core.py, lab_tools/molecular/restriction/cli.py, tests/test_restriction.py — Overhang identity, not just type, determines compatible-end ligation. | proposed
