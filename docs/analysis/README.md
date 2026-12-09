# Analysis reports

The analysis write-ups are kept as living documents on claude.ai rather than
frozen copies here, so that comments and revisions have one home and the repo
does not drift from them. Each is linked below with what it contains.

To freeze a copy into this folder, open the document and use its Export menu
(under the document's name) to save Markdown, then commit it alongside this file.

| Report | Contents |
|---|---|
| [Batch 1 Interim Analysis](https://claude.ai/artifact/2djsZAfS1iEomSm8UWw1wA) | Run quality, the six validation targets, PRCC sensitivity rankings, zonation, the stop-rule evaluation, and the limitations to carry into the paper. Written in plain language with a key-terms section. |
| [Batch 1 Numerical Results](https://claude.ai/artifact/KD9vv8L5W5X9EPRtUFZsRr) | Every output's distribution with its drivers, six key findings, the 12 parameter sets that pass all targets, and what each implies. Introduces the race index. |
| [Batch 1 Follow-Up](https://claude.ai/artifact/8Aw6NDnTBsJSASyy5qamvG) | The four December investigations: the MRP3 ledger diagnosis and fix, why the model cannot reproduce Gilbert's spread, the bile reparameterisation, and the clinical framing. |
| [Session Handover](https://claude.ai/artifact/5SY7e4S64Ee1zQqHx4k1bN) | Model context, workstation and sweep-runner access, sweep design, results locations, deliverables and open work. |

## Headline numbers, batch 1

- 112 of 120 runs valid; seed noise under 0.6% of the sweep spread.
- Serum unconjugated bilirubin in range in every valid run: 6.0-7.7 uM healthy,
  18.9-20.8 uM Gilbert's, a ratio of 2.7-3.2 in every set.
- 12 of 55 sets pass all six clinical targets; bile monoglucuronide share is the
  binding constraint.
- Conjugate is higher pericentrally in 56 of 57 healthy sets (median PV/PP 1.55).
- The pre-registered stop rule was not met and is unlikely to be met after batch 2.

## Known issues to fix before the final analysis

1. The conjugate ledger leaks through the post-hoc claw-back of unmet reuptake;
   see `tools/mrp3_fix/PATCH_NOTES.md`. This changes which runs are valid.
2. `GilbertsUGTFraction`, `BilirubinProductionRate` and `FuAlbumin` are fixed, so
   the model cannot reproduce between-patient variation in Gilbert's.
3. The four bile kinetic parameters are sampled independently, which inflates the
   monoglucuronide spread; sample the race index instead.
