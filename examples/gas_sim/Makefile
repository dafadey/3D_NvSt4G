all: valve_transition valve_source wing_flow wing_flow_draw

NVST := ../../

COMPILE := g++ -fPIC -g -O3 -I${NVST} -fopenmp -c
	
valve_transition.o: valve_transition.cpp utils.h mesh.h point.h simpledraw2D.h
	${COMPILE} -DSIMPLEDRAW -DNVSTPATH="\"${NVST}/"\" $< -o $@

valve_source.o: valve_source.cpp utils.h mesh.h point.h simpledraw2D.h
	${COMPILE} -DSIMPLEDRAW -DNVSTPATH="\"${NVST}/"\" $< -o $@
	
wing_flow_draw.o: wing_flow.cpp utils.h mesh.h point.h simpledraw2D.h
	${COMPILE} -DSIMPLEDRAW -DNVSTPATH="\"${NVST}/"\" $< -o $@

wing_flow.o: wing_flow.cpp utils.h mesh.h point.h simpledraw2D.h
	${COMPILE} $< -DNVSTPATH="\"${NVST}/"\" -o $@

point.o: point.cpp point.h
	${COMPILE} $< -o $@
mesh.o: mesh.cpp mesh.h point.h
	${COMPILE} $< -o $@
utils.o: utils.cpp utils.h mesh.h point.h
	${COMPILE} $< -o $@

simpledraw2d_glfw3.o: simpledraw2d_glfw3.cpp
	${COMPILE} -DSIMPLEDRAW $< -o $@
	
font.o: font.dat
	objcopy -I binary -O elf64-x86-64 --binary-architecture i386 $^ $@

valve_transition: valve_transition.o point.o mesh.o utils.o simpledraw2d_glfw3.o font.o
	g++ -fPIC $^ -fopenmp -lOpenCL -lGL -lglfw ${NVST}/nvst.so -Wl,-rpath=${NVST} -o $@

valve_source: valve_source.o point.o mesh.o utils.o simpledraw2d_glfw3.o font.o
	g++ -fPIC $^ -fopenmp -lOpenCL -lGL -lglfw ${NVST}/nvst.so -Wl,-rpath=${NVST} -o $@

wing_flow_draw: wing_flow_draw.o point.o mesh.o utils.o simpledraw2d_glfw3.o font.o
	g++ -fPIC $^ -fopenmp -lOpenCL -lGL -lglfw ${NVST}/nvst.so -Wl,-rpath=${NVST} -o $@

wing_flow: wing_flow.o point.o mesh.o utils.o
	g++ -fPIC $^ -fopenmp -lOpenCL ${NVST}/nvst.so -Wl,-rpath=${NVST} -o $@

clean:
	rm -f *.o valve_transition valve_source wing_flow wing_flow_draw
