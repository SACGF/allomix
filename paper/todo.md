# To do

Open work on the paper. Delete an item when it is done. How to work on the repo is in
`CLAUDE.md` and `docs/paper.md`.

## For the author

- [ ] **JMD conformance** (rules in `paper/jmd_guide.md`). Points where the draft may not
  follow the guide:
  - **Supplementary Methods (S1 to S11):** the guide says method detail in supplementary
    material is not acceptable. Decide whether to move them into Methods or keep them and
    risk an editor asking.
  - **First person:** the guide asks for minimal "we/our/us" and prefers the passive.
    There are about 45 uses (most in Methods, Results and Discussion).
  - **Abstract at the limit:** exactly 220 of 220 words, so any added word fails
    `vibepaper wordcount --check`.
  - **AI disclosure:** a "Declaration of AI and AI-assisted technologies in the writing
    process" section is needed if AI tools were used in writing.
  - **Article type:** Regular Article or Technical Advance (same limits and charges).
  - **Manuscript formatting** (guide: https://www.sciencedirect.com/journal/the-journal-of-molecular-diagnostics/publish/guide-for-authors):
    JMD sets no body font, and the first submission can be in any format. Revisions must
    be Word, double-spaced, with page and line numbers. `paper/reference.docx` (from
    `paper/scripts/make_reference_docx.py`) applies Times New Roman 12 pt, double spacing
    and line numbers. **Page numbers are not added yet**: insert them in Word, or add a
    footer to the template, before a revision. Re-check if the paper moves journal.
