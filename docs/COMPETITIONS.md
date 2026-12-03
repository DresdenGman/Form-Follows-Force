# Competitions and journals

A list of places that might fit a high-school project about design and simulation. **Every date below must be verified on the official site before you rely on it.** Pages change, cycles close, and a secondary blog is not a deadline. This note was assembled on 3 December 2026.

Nothing here says the project has been entered or has placed.

## Design

| Venue | What it seems to be | What to verify |
| --- | --- | --- |
| Cooper Hewitt, Smithsonian Design Museum, National High School Design Competition | A national high-school design competition. The 2026 rules PDF and flyer, consulted 3 December 2026, gave an entry deadline of 2 February 2026, 11:59 p.m. Eastern, which is before this writing date. That cycle should be treated as closed unless the museum says otherwise. | https://www.cooperhewitt.org/ (search the current “design competition” page). Confirm eligibility, the prompt, the parent-consent form, and whether a new cycle is open. The 2026 rules also restricted entry to students in the 50 U.S. states and D.C. |
| National YoungArts Foundation | A portfolio award across arts disciplines. Design or visual arts may or may not match a CAD-and-math project in a given year. | https://www.youngarts.org/ — categories, grade limits, and the deadline. |
| Core77 Design Awards, student work | A professional design award with student entries in some years. Easy to miss the rules and enter the wrong category. | https://www.core77.com/ — whether a student track exists this cycle and what the fee is. |

A science-fair board can also be a design argument. If you enter one, the claim on the board has to match `results/SUMMARY.md`: simulation, not a load test, unless you have by then filled in the testing CSVs.

## Science fairs and research competitions

| Venue | Route | What to verify |
| --- | --- | --- |
| Regeneron ISEF | You do not apply directly. You place at a Society for Science-affiliated fair. | https://www.societyforscience.org/isef/ — eligibility, the affiliated-fair calendar, and display rules. A secondary listing consulted the same day mentioned a May 2027 fair in Los Angeles. Do not treat that as official until Society for Science publishes it. |
| Regeneron Science Talent Search | A research-paper competition for U.S. high-school seniors. The paper in `paper/` is a start only if you are eligible and the year’s rules allow a computational project of this kind. | https://www.societyforscience.org/regeneron-sts/ — grade, citizenship or residency rules, and the deadline. |
| Junior Science and Humanities Symposium (JSHS) | Regional symposia, often with a military-sponsored national round, for STEM research talks. | https://jshs.org/ — your regional deadline and whether computational mechanics is in scope. |
| Your regional or state science fair | The practical path. Rules on prior research, team size, and display safety are local. | The fair’s own site. A simulation project still needs a log: commit history, the test file, and, once they exist, the physical-test sheets. |

TODO(Dresden): write down the fair you can actually reach from your school, and the teacher who would sign the forms. Do not list a mentor you do not have.

## Journals that publish high-school work

| Journal | Notes | What to verify |
| --- | --- | --- |
| National High School Journal of Science (NHSJS) | Publishes high-school research. A fair submission is the simulation paper with the MBB validation and the design studies, not a claim of experimental stiffness. | https://nhsjs.com/ — author guidelines, fees, and review time. |
| The Curieux Academic Journal | A high-school journal. Confirm scope and whether they charge on acceptance. | Search the current Curieux site and read the submission page. Do not rely on a remembered URL. |

Do not submit the same manuscript to two journals at once unless both say simultaneous submission is allowed.

## What a strong entry would contain, and what this repo already has

Already true:

- A checkable benchmark against Andreassen et al. 2011, Figure 3.
- Three designed objects with conventional baselines and saved meshes.
- An explicit limitation section: linear elasticity, no buckling, no physical test.
- A protocol for the missing experiment, so a judge can see that the gap is planned rather than hidden.

Not yet true, and worth more than another render:

- A printed model and a table of measured deflection.
- TODO(Dresden): your name on the lab notes, in your handwriting or in a commit you make after you run the test.
- A sentence on what you would change in the chair after seeing it fail. That sentence cannot be written before the test.

## Portfolio pieces, not competitions

USC Iovine and Young, Cornell’s design programs, and the MIT maker portfolio are applications, not contests. TODO(Dresden): download this year’s prompt and match the length. The poster in `media/promo/poster.png` is a leave-behind, not the essay.
