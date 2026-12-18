* Example 5: a formative block and bootstrap inference (ECSI model)
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: estimate ---
* Quality is measured in a formative way (<), the other blocks in a reflective way (>)
sysuse ecsimobi, clear
plssem (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) ///
       (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5) (Quality < PERQ1-PERQ7)        ///
       (Value > PERV1-PERV2),                                                       ///
       structural(Expectation Image, Quality Expectation, Value Expectation Quality, ///
                  Satisfaction Value Quality Image Expectation,                     ///
                  Complaints Satisfaction, Loyalty Complaints Satisfaction Image)   ///
       wscheme(path) boot(500) seed(12345) nodiscrimtable

* --- chunk: weights ---
* outer weights of the formative block, with their bootstrap standard errors
matrix ow = e(outerweights)
matrix se = e(ow_se)
matrix Q = ow["PERQ1".."PERQ7", "Formative:Quality"], se["PERQ1".."PERQ7", "Formative:Quality"]
matrix colnames Q = weight std_err
matrix list Q, format(%6.3f)

* --- chunk: ci ---
estat ci, type(percentile)

* --- chunk: diagram ---
plssemplot, innermodel stars
graph export "../../assets/examples/ex5_innermodel.svg", replace
