# FILENAME=lib_M/Material_Model.py
# FILENAME=lib_M/O_Material_Model.py
# FILENAME=BEE_Model.py
# FILENAME=BOE_Model.py
FILENAME=BOSIM.py
# FILENAME=lib_O/Coupler_Model.py
# FILENAME=lib_O/MMI_Model.py
# FILENAME=lib_O/MMI_Model-org.py
# FILENAME=lib_O/MMI_Model-bck.py
#
# FILENAME=lib_O/PhaseShifter_Model.py
# FILENAME=study/PSStudy.py
# FILENAME=study/MZStudy.py
# FILENAME=study/plot3D.py
# FILENAME=study/MRStudy.py
# FILENAME=variation/processvar.py
# FILENAME=variation/pv.py
# FILENAME=study/pvstudy.py
# FILENAME=lib_O/Waveguide_Model.py
#
# FILENAME=lib_O/MZI_Model.py
# FILENAME=lib_O/MR_Model.py
# FILENAME=study/MRStudy.py
#
# FILENAME=lib_E/PN_Model.py
# FILENAME=lib_E/diode_spice.py
# FILENAME=lib_E/PIN_Model.py
# FILENAME=BEE_Model.py
#
# FILENAME=fenics/heat_solver_2D_control.py
#
# FILENAME=addHeaderBOSIM.py
# FILENAME=release.py

all: clean
	python3 $(FILENAME)

install:
	# compile the Metric
	cd Metric && make clean && make -j8 FILE=wpneim-p.cpp && mv wpneim-p.exe ../EIM
	cd Metric && make clean && make -j8 FILE=wgeim.cpp && mv wgeim.exe ../EIM
	# choose the data file
	cd data && rm -f temp && ln -s MZ/PIN-MZI temp
	@echo
	@echo "You have successfully installed BOSIM!"

edit:
	vi $(FILENAME)

show:
	feh -x -d ./data/temp/output/*.png

gal:		# gallergy
	feh -t -x -rSfilename -E 400 -y 400 -W 2000 ./data/temp/output/*.png

clean:			# remove results
	rm -rf __pycache__
	rm -rf *.pyc
	rm -rf core
	rm -rf ./study/__pycache__
	rm -rf ./lib_E/__pycache__
	rm -rf ./lib_O/__pycache__
	rm -rf ./lib_M/__pycache__
	rm -rf ./study/__pycache__
	rm -rf ./data/temp/output/*.png
	rm -rf ./data/temp/output/*.eps
	rm -rf ./data/temp/output/*.pdf

gif:
	convert -delay 150 "./data/temp/output/inout"*.png "./data/temp/output/inout.gif"
	convert -delay 150 "./data/temp/output/inside-"*.png "./data/temp/output/inside.gif"

dist-clean: 		# remove interval results
	rm ./data/temp/MMI/MMI.h5

rename:
	for f in *.pdf
	do
	    name=${f/\'/}
	    mv $f $name
	done
