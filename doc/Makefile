all: adaptive_doc.pdf

adaptive_doc.pdf : adaptive_doc.tex mybib.bib
	pdflatex $<
	bibtex $(basename $<)
	pdflatex $<
	pdflatex $<

clean:
	rm -f adaptive_doc.{aux,bbl,blg,log,pdf}
