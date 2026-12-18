* Example 4: mediation, indirect and total effects
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: estimate ---
* Appearance mediates the effect of Attractive on Muscle and on Weight;
* the direct paths from Attractive are also part of the model
sysuse workout2, clear
plssem (Attractive > face sexy) (Appearance > body appear attract)  ///
       (Muscle > muscle strength endur) (Weight > lweight calories cweight), ///
       structural(Appearance Attractive, Muscle Appearance Attractive, ///
                  Weight Appearance Attractive) nomeastable nodiscrimtable

* --- chunk: total ---
estat total

* --- chunk: indirect ---
estat indirect, effects(Muscle Appearance Attractive, Weight Appearance Attractive) ///
      boot(500) seed(12345)

* --- chunk: mediate ---
estat mediate, indep(Attractive) med(Appearance) dep(Muscle) breps(500) seed(12345) zlc rit rid
