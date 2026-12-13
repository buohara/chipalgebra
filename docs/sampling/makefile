# Working note on transforms and sampling with whole-number rotors (no bibliography).
# Fonts: docs/lfunction/fonts (linked here as ./fonts).
sampling.pdf: sampling.tex
	lualatex sampling.tex
	lualatex sampling.tex

check:
	python3 ../../experiments/sampling/worked_examples.py

clean:
	rm -f *.aux *.log *.out
