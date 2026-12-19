* Getting started with plssem
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: data ---
sysuse workout2, clear
codebook face sexy body appear attract muscle strength endur, compact

* --- chunk: estimate ---
plssem (Attractive > face sexy) (Appearance > body appear attract) ///
       (Muscle > muscle strength endur),                             ///
       structural(Appearance Attractive, Muscle Appearance)

* --- chunk: diagram ---
plssemplot, innermodel estimates
graph export "../../assets/examples/gs_innermodel.svg", replace

* --- chunk: htmt ---
estat htmt

* --- chunk: indirect ---
estat indirect, effects(Muscle Appearance Attractive)
