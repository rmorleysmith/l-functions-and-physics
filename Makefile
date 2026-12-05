# make venv    create .venv with the pinned packages
# make check   run every script: each asserts the numbers it prints and redraws its figures
# make pdf     build the notes with latexmk (needs a TeX Live installation) and copy them to pdf/
PY ?= $(CURDIR)/.venv/bin/python
SCRIPTS = overview_map twelve_tones lattice_waves gauss_sums_waves light lfunction_picture golden_ratio standard_model impulses_packets light_cone zeros_statistics spheres shell_anisotropy hearing_lattices lattice_divergence motion_and_flow lattice_stability ionic_crystals class_group_lfunctions hecke_and_periods siegel_simplices_hurwitz fermat_motives_simplices
NOTES = notes/00-overview-and-bridges/overview-and-bridges \
        notes/01-twelve-tones/twelve-tones \
        notes/02-characters-and-waves/characters-and-waves \
        notes/03-light/light \
        notes/04-what-an-l-function-is/what-an-l-function-is \
        notes/05-golden-ratio/golden-ratio \
        notes/06-number-theoretic-standard-model/number-theoretic-standard-model \
        notes/07-impulses-packets-spectra/impulses-packets-spectra \
        notes/08-light-cone-and-spheres/light-cone-and-spheres \
        notes/09-zeros-as-energy-levels/zeros-as-energy-levels \
        notes/10-spheres/spheres \
        notes/11-four-relations/four-relations \
        notes/12-lattice-divergence/lattice-divergence \
        notes/13-speed-spread-swirl/speed-spread-swirl \
        notes/14-lattice-stability/lattice-stability \
        notes/15-ionic-crystals/ionic-crystals \
        notes/16-class-group-lfunctions/class-group-lfunctions \
        notes/17-hecke-and-periods/hecke-and-periods \
        notes/18-siegel-simplices-hurwitz/siegel-simplices-hurwitz \
        notes/19-fermat-motives-and-simplices/fermat-motives-and-simplices

.PHONY: venv check pdf

venv:
	python3 -m venv .venv && .venv/bin/pip install -r requirements.txt

check:
	@cd scripts && for s in $(SCRIPTS); do echo "== $$s"; $(PY) $$s.py || exit 1; done

pdf:
	@mkdir -p pdf
	@for f in $(NOTES); do latexmk -pdf -cd -interaction=nonstopmode -halt-on-error $$f.tex || exit 1; cp $$f.pdf pdf/; done
