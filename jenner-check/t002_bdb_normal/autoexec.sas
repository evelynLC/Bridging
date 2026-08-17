options obs=100; /* cap input rows for the captured run */

/* Pin the RNG seed so the captured run is reproducible; the source script called
   RAND("NORMAL", ...) unseeded, which is nondeterministic run to run. */
data _null_;
  call streaminit(20260817);
run;
