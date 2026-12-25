#!/bin/bash
# Markdown -> Word -> page layout -> PDF. use: ./make.sh 1   (2, 3, 4)
set -e; cd "$(dirname "$0")"; n=$1; tmp=$(mktemp -d)
version=$(sed -n '3p' marion_$n.md | sed 's/ · .*//'); title=$(sed -n '1s/^# //p' marion_$n.md); roman=(x I II III IV V VI VII VIII IX X)
pandoc marion_$n.md -f markdown+smart+pipe_tables-implicit_figures --resource-path=. -t docx -o $tmp/a.docx
python3 layout.py $tmp/a.docx $tmp/marion_survey_$n.docx "Marion Survey ${roman[$n]}, ${version,}" "$title"
soffice --headless --convert-to pdf --outdir $tmp $tmp/marion_survey_$n.docx >/dev/null 2>&1
cp $tmp/marion_survey_$n.pdf ../marion_survey_$n.pdf; [ -n "$2" ] && cp $tmp/marion_survey_$n.docx "$2"; pdfinfo ../marion_survey_$n.pdf | grep -E "Pages|File size"
