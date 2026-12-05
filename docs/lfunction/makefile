all:
	lualatex lfunction.tex
	bibtex lfunction
	lualatex lfunction.tex
	lualatex lfunction.tex

check:
	python3 $(HOME)/lfunction/scripts/check_sta.py

clean:
	rm -f lfunction.aux lfunction.bbl lfunction.blg lfunction.log lfunction.out
