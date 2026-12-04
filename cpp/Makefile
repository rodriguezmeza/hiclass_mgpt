CXX = g++
CXXFLAGS = -O2 -std=c++11 -pthread -MMD -MP
CPPFLAGS = -I../include -I../gravity_smg/include -I../external/HyRec2020 -I../external/RecfastCLASS -I../external/heating -I../mgpt -I../mgpt/models -I../mgpt/fkPT -I../mgpt/GSM
all: testKlass
testKlass: testKlass.o Engine.o ClassEngine.o ../libclass.a
	$(CXX) $(CXXFLAGS) $^ -lm -o $@
%.o: %.cc ClassEngine.hh Engine.hh
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@
../libclass.a:
	$(MAKE) -C .. libclass.a
clean:
	$(RM) *.o *.d testKlass

-include $(wildcard *.d)
