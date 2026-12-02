# SPARTA patches (not used)

SpartU2 uses unpatched SPARTA at git commit `dc8edf99` ([sparta/README.md](../../sparta/README.md#sparta-version)).
These patches were written for SpartU2 in December 2026, none by the SPARTA developers. They are
kept for reference only.

| Patch | What it does |
|---|---|
| `sparta-24Sep2025-emit-surf-custom.patch` | 24Sep2025: any `fix emit/surf … custom` option segfaults. Same change as upstream's fix of 30 Sep 2025. |
| `sparta-24Sep2025-emit-surf-custom-fixup.patch` | Adds a counter reset that the first version of the patch above left out. |
| `sparta-24Sep2025-emit-surf-temp.patch` | 24Sep2025: the custom temperature is ignored and the arc emits at 273 K. Upstream's Dec 2025 commits b7e5d80, a6d8d5a and 6ef97a7, moved to where 24Sep2025 has that code. |
| `sparta-24Sep2025-emit-surf-tally-weight.patch`, `sparta-dc8edf99-emit-surf-tally-weight.patch` | Ours; not upstream (Dec 2026). `compute surf` weights the particles that `fix emit/surf` emits with a stale weight. Only matters for `compute surf` on emitting surfaces, which SpartU2 no longer uses. |

The 24Sep2025 patches apply in the order listed (the fixup only on a source given the first
version of the custom patch). The dc8edf99 patch has not been compiled.
