all:
	lualatex lfunction.tex
	bibtex lfunction
	lualatex lfunction.tex
	lualatex lfunction.tex

check:
	python3 ../../experiments/mesh_lfunction/cell_derivative.py

clean:
	rm -f lfunction.aux lfunction.bbl lfunction.blg lfunction.log lfunction.out
