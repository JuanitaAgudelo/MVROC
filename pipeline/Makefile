.PHONY: help install get_gdrive_data get_public_data get_outputs backup cleanall cleanstep

# cwd for these targets is pipeline/ (same as the stage drivers).

# Empty stage folders left by cleanall (PATTERN layout).
STAGE_DIRS = \
	outputs/crossmatches \
	outputs/orbits \
	outputs/classification \
	outputs/classification/classification_figures \
	outputs/states \
	outputs/mois \
	outputs/legacy \
	outputs/periodograms \
	outputs/periodograms/periodograms_figures \
	outputs/foldings \
	outputs/foldings/foldings_figures \
	outputs/mics \
	outputs/solutions \
	outputs/solutions/solutions_figures \
	outputs/solutions/solutions_data \
	outputs/remics \
	outputs/taxonomies \
	outputs/taxonomies/taxonomies_figures \
	outputs/shapefits \
	outputs/shapefits/shapefits_figures \
	outputs/sizes \
	outputs/dynamics \
	outputs/dynamics/libration_states \
	outputs/dynamics/dynamics_figures \
	outputs/mvroc \
	outputs/products

# Stage names accepted by cleanstep (outputs/<STEP>).
STAGES = crossmatches orbits classification states mois legacy periodograms foldings mics solutions remics taxonomies shapefits sizes dynamics mvroc products

help:
	@echo "MVROC pipeline"
	@echo ""
	@echo "  make install          - Install Python deps from .bin/requirements.txt"
	@echo "  make get_gdrive_data  - Download pipeline inputs from Google Drive"
	@echo "  make get_public_data  - Refresh obs + MPCORB; fetch SPICE kernels from Drive"
	@echo "  make get_outputs      - Download and unpack the outputs archive from Drive"
	@echo "  make backup           - Pack outputs and copy the archive to Google Drive"
	@echo "  make cleanall         - Remove stage outputs; keep code and inputs"
	@echo "  make cleanstep STEP=periodograms  - Remove outputs of one stage"
	@echo ""

install:
	python3 -m pip install -r .bin/requirements.txt

get_public_data:
	python3 .bin/get_public_data.py

get_gdrive_data:
	python3 .bin/get_gdrive_data.py

get_outputs:
	python3 .bin/get_pipeline_outputs.py

backup:
	python3 .bin/backup_pipeline_outputs.py

# Permanent gallapp class list for folding classification.
GALLAPP_CLASSES = outputs/foldings/.gallapp_classes
GALLAPP_CLASSES_BACKUP = ../pipeline.backup/outputs/periodograms/figures/.gallapp_classes

# Permanent gallapp class list for solution light-curve classification.
SOLUTIONS_FIG_DIR = outputs/solutions/solutions_figures
SOLUTIONS_GALLAPP_CLASSES = $(SOLUTIONS_FIG_DIR)/.gallapp_classes
SOLUTIONS_GALLAPP_SOURCE = .bin/gallapp_classes_solutions

# Restore the tree to the start of processing: drivers + inputs, no stage products.
# Does not touch inputs/ (obs, MPCORB, kernels) or the local gdrive-repo link.
# Keeps outputs/foldings/.gallapp_classes and the solution class list.
cleanall:
	@if [ -f $(GALLAPP_CLASSES) ]; then cp $(GALLAPP_CLASSES) .gallapp_classes.keep; fi
	@if [ -f $(SOLUTIONS_GALLAPP_CLASSES) ]; then cp $(SOLUTIONS_GALLAPP_CLASSES) .gallapp_classes_solutions.keep; fi
	rm -rf outputs
	mkdir -p $(STAGE_DIRS)
	@if [ -f .gallapp_classes.keep ]; then mv .gallapp_classes.keep $(GALLAPP_CLASSES); \
	elif [ -f $(GALLAPP_CLASSES_BACKUP) ]; then cp $(GALLAPP_CLASSES_BACKUP) $(GALLAPP_CLASSES); fi
	@mkdir -p $(SOLUTIONS_FIG_DIR)
	@if [ -f .gallapp_classes_solutions.keep ]; then mv .gallapp_classes_solutions.keep $(SOLUTIONS_GALLAPP_CLASSES); \
	elif [ -f $(SOLUTIONS_GALLAPP_SOURCE) ]; then cp $(SOLUTIONS_GALLAPP_SOURCE) $(SOLUTIONS_GALLAPP_CLASSES); fi
	rm -f .DS_Store
	find . -type d -name '__pycache__' -prune -exec rm -rf {} +
	@echo "pipeline cleaned: outputs/ emptied; inputs/ and drivers kept"

# Remove every product of one stage and leave outputs/<STEP>/ empty.
# Example: make cleanstep STEP=periodograms
# foldings keeps outputs/foldings/.gallapp_classes.
# solutions keeps outputs/solutions/solutions_figures/.gallapp_classes.
cleanstep:
	@test -n "$(STEP)" || { echo "Usage: make cleanstep STEP=<stage>"; echo "Stages: $(STAGES)"; exit 2; }
	@case " $(STAGES) " in *" $(STEP) "*) ;; *) echo "Unknown STEP=$(STEP)"; echo "Stages: $(STAGES)"; exit 2 ;; esac
	@if [ "$(STEP)" = foldings ] && [ -f $(GALLAPP_CLASSES) ]; then cp $(GALLAPP_CLASSES) .gallapp_classes.keep; fi
	@if [ "$(STEP)" = solutions ] && [ -f $(SOLUTIONS_GALLAPP_CLASSES) ]; then cp $(SOLUTIONS_GALLAPP_CLASSES) .gallapp_classes_solutions.keep; fi
	rm -rf outputs/$(STEP)
	mkdir -p outputs/$(STEP)
	@if [ "$(STEP)" = foldings ]; then \
		if [ -f .gallapp_classes.keep ]; then mv .gallapp_classes.keep $(GALLAPP_CLASSES); \
		elif [ -f $(GALLAPP_CLASSES_BACKUP) ]; then cp $(GALLAPP_CLASSES_BACKUP) $(GALLAPP_CLASSES); fi; \
	fi
	@if [ "$(STEP)" = solutions ]; then \
		mkdir -p $(SOLUTIONS_FIG_DIR); \
		if [ -f .gallapp_classes_solutions.keep ]; then mv .gallapp_classes_solutions.keep $(SOLUTIONS_GALLAPP_CLASSES); \
		elif [ -f $(SOLUTIONS_GALLAPP_SOURCE) ]; then cp $(SOLUTIONS_GALLAPP_SOURCE) $(SOLUTIONS_GALLAPP_CLASSES); fi; \
	fi
	@echo "cleaned outputs/$(STEP)"
