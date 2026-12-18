* Example 1: a basic PLS-SEM model with reflective measurement
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: data ---
sysuse workout2, clear
codebook, compact

* --- chunk: estimate ---
plssem (Attractive > face sexy) (Appearance > body appear attract)  ///
       (Muscle > muscle strength endur) (Weight > lweight calories cweight), ///
       structural(Appearance Attractive, Muscle Appearance, Weight Appearance)

* --- chunk: scores ---
* the latent variable scores are stored in new variables
summarize Attractive Appearance Muscle Weight

* --- chunk: diagram ---
plssemplot, outermodel estimates
graph export "../../assets/examples/ex1_outermodel.svg", replace
