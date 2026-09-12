needleman_wunsch_lib.so: src/needleman_wunsch.c
	gcc -Wall -Wextra -shared -fPIC -O3 src/needleman_wunsch.c -o needleman_wunsch_lib.so
