all:
	lualatex lfunction.tex
	bibtex lfunction
	lualatex lfunction.tex
	lualatex lfunction.tex

check:
	python3 ../../experiments/mesh_lfunction/cell_derivative.py
	python3 ../../experiments/mesh_lfunction/projector_mod_p.py
	python3 ../../experiments/mesh_lfunction/paths_mod_p.py

clean:
	rm -f lfunction.aux lfunction.bbl lfunction.blg lfunction.log lfunction.out
