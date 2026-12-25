# The texts of the papers, and how a new version is made

- `marion_1.md` to `marion_4.md` are the papers as Markdown (pandoc). The pictures lie in `../../figures/`.
- `make.sh 1` turns `marion_1.md` into `../marion_survey_1.pdf`. It needs pandoc, LibreOffice and Python with `python-docx`.
- `layout.py` sets the page, the fonts and the tables.

**A new version.** The second line of each text holds the version, the date and the author line. Every version has a list "Changes in version ..." near the end that says what was corrected. alphaXiv keeps all versions of a paper online.

**Before a version goes out,** a separate instance of the AI model, which did not write the text, checks each changed sentence against the tables of this repository.
