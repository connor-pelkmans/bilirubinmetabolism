# Bilirubin Studio

One app for the whole CC3D bilirubin lobule project: single runs, the lobule
view, charts, the uncertainty sweep, its pipeline, targets, results and
housekeeping. It opens in its own window using the Edge engine built into
Windows.

## Getting the .exe (once)

1. Double-click **`Build Studio.bat`** in this folder. It takes 2–5 minutes and
   needs internet the first time. Nothing is installed into CompuCell3D.
2. **`Bilirubin Studio.exe`** appears in the Simulation folder. Pin it to the
   taskbar.

**Updating later needs no rebuild.** The .exe runs `Studio\studio.py` from this
folder when it exists, so replacing that one file updates the app.

If the build ever fails, **`Run Studio without building.bat`** starts the same
app with CompuCell3D's Python.

The older `Sweep Studio` folder and `Bilirubin Sweep Studio.exe` are no longer
needed. You can delete them.

## Pages

| Page | What it's for |
|---|---|
| **Overview** | A next-step card that tells you what to do and does it, headline numbers, everything currently running with progress bars, and an activity log that also covers what happened while you were away. |
| **Runs** | Ordinary CC3D runs. Pick a **condition** (healthy, Gilbert's, haemolysis, CN-II, or project defaults), a **run length** (quick 1,200-MCS test, 1 or 6 sim-hours, the project length, or custom; it shows the expected wall time), **parameter overrides** for any pDict or SBML parameter (shows the current value and the fold change), notes, and **lattice snapshots**. Each run happens in a private copy of the project, so your files never change. Star runs to keep them findable, tag them (search finds tags), filter by starred, finished, failed or imported, and see key results (total bilirubin, serum UCB, conjugated share) in the table. Tick runs and press **Compare**. **Import results…** adds an older run folder or `bilirubin_diag` CSV so it can be charted and compared like a Studio run. **Slim down** deletes the bulky input copies of finished runs but keeps every result. **Export table** downloads the runs list with key results as CSV. Use the ••• menu on a run for charts, the lobule view, the live log, its folder, opening it in **CC3D Player**, running it again with the same settings, renaming, stopping or deleting. Presets save run setups you reuse. |
| **Compare runs** | Pick up to 8 runs (Studio runs, sweep runs, imported results, CSVs). Cards show each run's condition and target score; click one to make it the baseline. **What was different** lists every setting and parameter that differs, read from each run's own copy of the files and highlighted against the baseline. **What came out different** shows every output (targets, key outputs or all) scored the way targets are, with the % change from the baseline and ✓/✗ against the target. Overlay them in Charts or export the comparison as CSV. |
| **Live diagnostics** | Everything the run writes to its diagnostics files, updating every 3 seconds while it runs: pinned headline values with trend lines (click ★ on any output to pin it), the run's target checks scored the same way the sweep scores them, and every output grouped (serum, hepatocyte, zonation, fluxes, bile, atazanavir, windowed) with its latest value, change since the last row, change since the start, min/max and a trend line. Click any output for a full chart. Switch between bilirubin_diag, flow_diag, lobule_radial_diag and the other diag files, and see the last lines of the CC3D log underneath. Works for regular runs, sweep runs and saved CSVs. |
| **Parameters** | Every value the simulation uses, in four tabs: **Model settings** (pDictBilirubin.csv, the values the steppables read), **SBML kinetics**, **SBML species & compartments**, and **CC3D simulation** (every number in the CC3D XML: Potts, contact energies, plugins). Search, edit inline, see what you changed, then **Save to project** (every save keeps a timestamped backup that **Backups…** can restore), or **Try in a new run** to test the values on a run without changing the project. Parameters sampled by the sweep are marked *swept*. Saving changes only the edited numbers; every other character in the file is left as it was. |
| **Lobule viewer** | The cell lattice, like CC3D Player: colour by cell type, or by any per-cell value (unbound bilirubin, conjugates and other SBML species, sinusoid bilirubin, zone). Time slider and play button, zoom (scroll), pan (drag), click a cell to see its values, save as PNG. It follows a run while it is going: a run you just started takes over the view, the first snapshot is saved as soon as the lobule is built, and new snapshots appear by themselves. Runs without snapshots fall back to an end-of-run map built from the per-cell output files. |
| **Charts** | Compare up to 4 runs (regular, sweep, or saved CSVs) on any outputs, against the green target bands, with hover readouts. The **settling check** shows when each output stops changing, which tells you the shortest safe run length. |
| **Dymola export** | Turns the current model (SBML + pDict, including anything saved from the Parameters page) into one Modelica file Dymola can open: the SBML hepatocyte translated exactly, a whole-body model (plasma + one average hepatocyte scaled to the liver, closing the loop the way the steppables do), and ready-to-run scenarios (Healthy, Gilbert, CN-II, haemolysis, atazanavir). **Open in Dymola**, or **Run all scenarios in Dymola** (runs `RunAll.mos`). It also saves libRoadRunner reference values for checking the translation, can update itself whenever the model files change, and shows the generated source. Output goes to the `Dymola` folder next to `Simulation`. The whole-body model has no sinusoids, flow or zonation and is not calibrated against CC3D runs. |
| **Sweep** | The LHS sweep: arms, samples, how many run at once, Start/Pause/Stop. A live table shows every target value ✓/✗, with sorting, filters, multi-select actions and CSV export, plus target coverage. |
| **Pipeline** | Influence screen → build design → dry run → sweep test run → analyse, with live output. Rebuilding the design offers to archive old results first. |
| **Targets & priors** | Edit TARGETS inline (the column picker uses your real diagnostic columns) and the sweep settings. Set prior influences, or apply the screen's suggestions; measured parameters can't be narrowed. Every save keeps a `*.backup.py`. |
| **Results** | The analysis report, a PRCC sensitivity heatmap, a parameter-vs-output explorer, and which parameters the data actually constrain. |
| **Settings & tools** | Readiness checks, paths, Python test, the project's run length, cleanup, archiving, disk use, finding and killing leftover CC3D processes, and **Quit**. |

**Parameter sources (Zotero):** the Parameters page has a Source column. Connect Zotero once (Zotero settings…). "On this computer" reads your library straight from your Zotero data folder (usually C:\Users\<you>\Zotero), so it works even with Zotero closed; when Zotero 7 is open with "Allow other applications on this computer to communicate with Zotero" ticked it uses that connection instead. zotero.org with an API key also works. Studio reads your library and the full text Zotero has indexed, then suggests where each value came from: references cited next to the parameter in pDict, the SBML or the code (matched by author and year), and papers that print the value near words that describe it, with the passage shown. Confirm or reject each suggestion; confirmed sources are saved in `Simulation\parameter_sources.json`. Filter by confirmed, suggested, "cited but not in Zotero" or no source, and **Export sources** for a methods table.

**Google Drive auto-save (Settings → Google Drive auto-save):** saves every run's results and the model files it ran with to a Google Drive folder, every few minutes while it runs (10 by default) and once more when it ends. Only files that changed are copied. Each run gets its own folder named with the date and time it was created and its name (e.g. `2026-11-02 12-07 Gilbert's Steady State 2`), with diagnostics, per-cell files, the log, `studio_run.json` and the run's own copy of the code, XML, pDict and SBML. Lobule snapshots and the big network/geometry CSVs are optional. "_Current model" keeps a copy of the project's current model files. Two ways to connect: **Google Drive for desktop** (recommended: pick a folder inside `G:\My Drive`; Studio copies files there and the Drive app uploads them, no sign-in, works offline), or **Google account** (direct upload with your own Google Cloud OAuth client of type *Desktop app*, scope `drive.file`, so Studio only sees the files it creates; set the consent screen to *In production* or Google signs you out every 7 days). Runs from before you turn it on are only copied if you press **Save all existing runs**. Every run's ••• menu has **Save to Google Drive now** and **Open in Google Drive**. Studio stays open in the background until uploads finish.

**Names:** every output, cell value and parameter is shown in plain English with its code name in brackets, e.g. *Free UCB in hepatocyte (BLU_uM)*. Hover a name for what it means and how it's calculated.

Shortcuts: **Ctrl+1…9** switch pages, **N** opens a new run (on Runs). There's
a light/dark toggle at the bottom of the sidebar.

## Things to know

- **Studio stays up while its window is open**, even minimised or behind other windows. If the connection drops it shows "Reconnecting…" and recovers by itself, including after Studio is restarted.
- **Closing the window never stops runs.** Studio keeps working in the
  background while anything is running, and quits itself about 3 minutes after
  the window closes once everything has finished. Opening the .exe again
  reconnects to it. **Settings → Quit Studio** asks whether to stop runs.
- **The computer stays awake** while runs are active (Overview toggle). The
  screen can still turn off.
- **Notifications:** turn them on in Overview to get a desktop notification and
  a sound when runs finish.
- **Regular runs** live in `CC3D_Studio_runs` next to the sweep runs folder (you
  can change this in Settings). Each one is a complete copy of the project, so
  you can open it in CC3D Player exactly as it ran.
- **Snapshots** add a small recorder (`studio_snapshot.py`) to the run's copy
  only. It saves which cell owns each pixel plus per-cell values every N MCS,
  about 1 MB each.
- **Logs and settings** are in `%APPDATA%\BilirubinStudio`. If the app won't
  open, see `studio_errors.log` there.
