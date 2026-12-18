* Example 2: assessing the measurement and structural models
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: estimate ---
sysuse workout2, clear
plssem (Attractive > face sexy) (Appearance > body appear attract)  ///
       (Muscle > muscle strength endur) (Weight > lweight calories cweight), ///
       structural(Appearance Attractive, Muscle Appearance, Weight Appearance) ///
       loadpval correlate(cross)

* --- chunk: htmt ---
estat htmt

* --- chunk: vif ---
estat vif

* --- chunk: f2 ---
estat f2

* --- chunk: ic ---
estat ic

* --- chunk: fit ---
estat fit

* --- chunk: blindfolding ---
* 187 observations are used: an omission distance of 7 does not divide 187
estat blindfolding, distance(7)
