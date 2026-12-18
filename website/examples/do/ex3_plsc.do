* Example 3: consistent PLS (plssemc) versus PLS (plssem)
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: pls ---
sysuse workout2, clear
plssem (Attractive > face sexy) (Appearance > body appear attract)  ///
       (Muscle > muscle strength endur) (Weight > lweight calories cweight), ///
       structural(Appearance Attractive, Muscle Appearance, Weight Appearance) ///
       nodiscrimtable
matrix b_pls = e(struct_b)

* --- chunk: plsc ---
plssemc (Attractive > face sexy) (Appearance > body appear attract)  ///
        (Muscle > muscle strength endur) (Weight > lweight calories cweight), ///
        structural(Appearance Attractive, Muscle Appearance, Weight Appearance) ///
        nodiscrimtable
matrix b_plsc = e(struct_b)

* --- chunk: compare ---
* path coefficients: PLS, then consistent PLS
matrix list b_pls, format(%6.3f)
matrix list b_plsc, format(%6.3f)
