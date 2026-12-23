.PHONY: help install get_gdrive_data get_public_data cleanall cleanstep

# cwd for these targets is pipeline/ (same as the stage drivers).

# Empty stage folders left by cleanall (PATTERN layout).
STAGE_DIRS = \
	outputs/crossmatches \
	outputs/orbits \
	outputs/classification \
	outputs/classification/classification_figures \
	outputs/states \
	outputs/mois \
	outputs/periodograms \
	outputs/periodograms/periodograms_figures \
	outputs/foldings \
	outputs/foldings/foldings_figures \
	outputs/mocs \
	outputs/solutions \
	outputs/solutions/solutions_figures \
	outputs/taxonomies \
	outputs/taxonomies/taxonomies_figures \
	outputs/mvroc

# Stage names accepted by cleanstep (outputs/<STEP>).
STAGES = crossmatches orbits classification states mois periodograms foldings mocs solutions taxonomies mvroc

help:
	@echo "MVROC pipeline"
	@echo ""
	@echo "  make install          - Install Python deps from .bin/requirements.txt"
	@echo "  make get_gdrive_data  - Download pipeline data from Google Drive"
	@echo "  make get_public_data  - Refresh obs + MPCORB; fetch SPICE kernels from Drive"
	@echo "  make cleanall         - Remove stage outputs; keep code and inputs"
	@echo "  make cleanstep STEP=periodograms  - Remove outputs of one stage"
	@echo ""

install:
	python3 -m pip install -r .bin/requirements.txt

get_public_data:
	python3 .bin/get_public_data.py

get_gdrive_data:
	python3 .bin/get_gdrive_data.py

# Permanent gallapp class list for folding classification.
GALLAPP_CLASSES = outputs/foldings/.gallapp_classes
GALLAPP_CLASSES_BACKUP = ../pipeline.backup/outputs/periodograms/figures/.gallapp_classes

# Restore the tree to the start of processing: drivers + inputs, no stage products.
# Does not touch inputs/ (obs, MPCORB, kernels) or the local gdrive-repo link.
# Keeps outputs/foldings/.gallapp_classes.
cleanall:
	@if [ -f $(GALLAPP_CLASSES) ]; then cp $(GALLAPP_CLASSES) .gallapp_classes.keep; fi
	rm -rf outputs
	mkdir -p $(STAGE_DIRS)
	@if [ -f .gallapp_classes.keep ]; then mv .gallapp_classes.keep $(GALLAPP_CLASSES); \
	elif [ -f $(GALLAPP_CLASSES_BACKUP) ]; then cp $(GALLAPP_CLASSES_BACKUP) $(GALLAPP_CLASSES); fi
	rm -f .DS_Store
	find . -type d -name '__pycache__' -prune -exec rm -rf {} +
	@echo "pipeline cleaned: outputs/ emptied; inputs/ and drivers kept"

# Remove every product of one stage and leave outputs/<STEP>/ empty.
# Example: make cleanstep STEP=periodograms
# foldings keeps outputs/foldings/.gallapp_classes.
cleanstep:
	@test -n "$(STEP)" || { echo "Usage: make cleanstep STEP=<stage>"; echo "Stages: $(STAGES)"; exit 2; }
	@case " $(STAGES) " in *" $(STEP) "*) ;; *) echo "Unknown STEP=$(STEP)"; echo "Stages: $(STAGES)"; exit 2 ;; esac
	@if [ "$(STEP)" = foldings ] && [ -f $(GALLAPP_CLASSES) ]; then cp $(GALLAPP_CLASSES) .gallapp_classes.keep; fi
	rm -rf outputs/$(STEP)
	mkdir -p outputs/$(STEP)
	@if [ "$(STEP)" = foldings ]; then \
		if [ -f .gallapp_classes.keep ]; then mv .gallapp_classes.keep $(GALLAPP_CLASSES); \
		elif [ -f $(GALLAPP_CLASSES_BACKUP) ]; then cp $(GALLAPP_CLASSES_BACKUP) $(GALLAPP_CLASSES); fi; \
	fi
	@echo "cleaned outputs/$(STEP)"
