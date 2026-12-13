all: lfunction.pdf lfunction2.pdf notes

# working notes (no bibliography)
NOTES = hestenes_mesh.pdf hestenes_constraint.pdf mass_note.pdf theories.pdf qed_primes.pdf
notes: $(NOTES)
$(NOTES): %.pdf: %.tex
	lualatex $*.tex
	lualatex $*.tex

# first draft (left as it is) and second draft
%.pdf: %.tex
	lualatex $*.tex
	bibtex $*
	lualatex $*.tex
	lualatex $*.tex

check:
	python3 ../../experiments/mesh_lfunction/cell_derivative.py
	python3 ../../experiments/mesh_lfunction/projector_mod_p.py
	python3 ../../experiments/mesh_lfunction/paths_mod_p.py

# checks for the second draft (about a minute)
check2:
	python3 ../../experiments/mesh_lfunction/cell_walks.py
	python3 ../../experiments/mesh_lfunction/prime_steps.py
	python3 ../../experiments/mesh_lfunction/turning_all_cells.py
	python3 ../../experiments/mesh_lfunction/worked_examples.py
	python3 ../../experiments/mesh_lfunction/ising.py
	python3 ../../experiments/mesh_lfunction/clock.py
	python3 ../../experiments/mesh_lfunction/ga.py
	python3 ../../experiments/mesh_lfunction/mesh4d.py
	cd ../../experiments/mesh_lfunction && python3 su2_mesh.py
	cd ../../experiments/mesh_lfunction && python3 electroweak.py
	cd ../../experiments/mesh_lfunction && python3 w_self.py
	cd ../../experiments/mesh_lfunction && python3 wzh_lfunction.py

clean:
	rm -f *.aux *.log *.out *.bbl *.blg
	rm -f lfunction.aux lfunction.bbl lfunction.blg lfunction.log lfunction.out
	rm -f lfunction2.aux lfunction2.bbl lfunction2.blg lfunction2.log lfunction2.out
