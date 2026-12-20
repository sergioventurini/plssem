{smcl}
{* *! version 0.1.1  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{vieweralsosee "plssem_mi" "help plssem_mi"}{...}
{vieweralsosee "plssemplot" "help plssemplot"}{...}
{vieweralsosee "plssem postestimation" "help plssem postestimation"}{...}
{viewerjumpto "Syntax" "plssem2excel##syntax"}{...}
{viewerjumpto "Description" "plssem2excel##description"}{...}
{viewerjumpto "Options" "plssem2excel##options"}{...}
{viewerjumpto "Remarks" "plssem2excel##remarks"}{...}
{viewerjumpto "Examples" "plssem2excel##examples"}{...}
{viewerjumpto "Stored results" "plssem2excel##results"}{...}
{viewerjumpto "Authors" "plssem2excel##authors"}{...}
{title:Title}

{p 4 17 2}
{hi:plssem2excel} {hline 2} Export the results of a PLS-SEM model to an Excel workbook


{marker syntax}{...}
{title:Syntax}

{p 8 12 2}
{cmd:plssem2excel} {cmd:using} {it:{help filename}} [{cmd:,} {it:options}]

{p 8 12 2}
{cmd:plssem2excel} {cmd:,} {opt dialog} [{it:options}]

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:File}
{synopt:{opt replace}}overwrite the workbook{p_end}
{synopt:{opt modify}}write into an existing workbook, replacing only the sheets written by {cmd:plssem2excel}{p_end}
{synopt:{opt dialog}}choose the file with the operating system's "Save as" window{p_end}
{syntab:Optional sheets}
{synopt:{opt stat:s}}add the {bf:Statistics} sheet (descriptive statistics of the indicators){p_end}
{synopt:{opt sco:res}}add the {bf:Scores} sheet (latent variable scores){p_end}
{synopt:{opth id(varname)}}identifier of the observations on the {bf:Scores} sheet; default is the observation number{p_end}
{synopt:{opt boot:strap}}add the {bf:Bootstrap} sheet (bootstrap replicates){p_end}
{syntab:Contents}
{synopt:{opt dig:its(#)}}number of decimals; default is the estimation's {cmd:digits()}, otherwise 3{p_end}
{synopt:{opt l:evel(#)}}confidence level of the bootstrap percentile intervals; default is {cmd:c(level)}{p_end}
{synopt:{opt nopic:ture}}do not insert the path diagram in the {bf:Summary} sheet{p_end}
{synopt:{opt plotop:tions(string)}}options passed to {helpb plssemplot}, e.g. {cmd:plotoptions(style(smartpls))}{p_end}
{synoptline}

{pstd}
{cmd:plssem2excel} works after {helpb plssem}, {helpb plssemc}, {cmd:plssemmat},
{cmd:plssemcmat}, {helpb plssem_mi} and {cmd:plssemc_mi}.


{marker description}{...}
{title:Description}

{pstd}
{cmd:plssem2excel} writes the results of the PLS-SEM model in memory to an
Excel workbook ({cmd:.xlsx}) with a fixed, self-documenting layout: one sheet
per part of the analysis, tables stacked vertically, each with a title and a
note stating what it contains and how the inference was obtained. Numbers are
written as numbers (with an Excel number format), not as text, so that they can
be used in further computations; missing values are empty cells.

{pstd}
After estimation, the output of {cmd:plssem}, {cmd:plssemc}, {cmd:plssemmat},
{cmd:plssemcmat}, {cmd:plssem_mi} and {cmd:plssemc_mi} ends with the link
{bf:Export results to Excel}: clicking it runs {cmd:plssem2excel, dialog},
which asks where to save the workbook. The link is shown only in interactive
sessions of Stata's graphical interface; it is suppressed by the estimation
commands' option {opt noexcellink}. A link refers to the results that were in
memory when it was printed: if another model has been estimated since, clicking
it produces an error instead of exporting the wrong results.

{pstd}
{cmd:plssem2excel} does not change the data or the estimation results in
memory.


{marker options}{...}
{title:Options}

{dlgtab:File}

{phang}
{opt replace} overwrites the whole workbook.

{phang}
{opt modify} writes into an existing workbook: the sheets that
{cmd:plssem2excel} writes are replaced (they are deleted and added again at the
end of the workbook), all the other sheets are left untouched. For example,
{cmd:modify scores} adds the {bf:Scores} sheet to a workbook exported earlier.
If the file does not exist, it is created. Without {opt replace} or
{opt modify}, an existing file is not overwritten (error 602).

{phang}
{opt dialog} opens the operating system's "Save as" window to choose the file;
cancelling the window exits without error. It cannot be combined with
{cmd:using} and is not available in batch mode or in console Stata.

{pstd}
If the file name has no extension, {cmd:.xlsx} is added; the old {cmd:.xls}
format is not supported.

{dlgtab:Optional sheets}

{phang}
{opt stats} adds the {bf:Statistics} sheet: number of observations, mean,
standard deviation, median, minimum, maximum and number of missing values of
each indicator, as stored by the estimation command's {opt stats} option or,
otherwise, computed on the estimation sample.

{phang}
{opt scores} adds the {bf:Scores} sheet: the latent variable scores, one row
per observation of the estimation sample. After {cmd:plssem_mi} and
{cmd:plssemc_mi} these are the scores averaged over the imputations, as stored
by those commands. The scores are taken from the variables created by the
estimation command; if the data have changed since the estimation, an error is
issued.

{phang}
{opth id(varname)} specifies a variable (numeric or string) identifying the
observations on the {bf:Scores} sheet; the default is the observation number.
It requires {opt scores}.

{phang}
{opt bootstrap} adds the {bf:Bootstrap} sheet: the bootstrap replicates of the
outer loadings, outer weights and path coefficients, one column per parameter
and one row per replicate. It requires a model fitted with {opt boot()} or,
after {cmd:plssem_mi} and {cmd:plssemc_mi}, with {cmd:method(bootmi)} or
{cmd:method(wbootmi)} (the replicates are not stored with
{cmd:method(miboot)}). A sheet exceeding Excel's limits (1,048,576 rows,
16,384 columns) is refused.

{dlgtab:Contents}

{phang}
{opt digits(#)} sets the number of decimals of the number formats (the full
precision of each number is kept in the cell). p-values always have 3 decimals,
with values below 0.001 shown as <0.001 through the number format.

{phang}
{opt level(#)} sets the confidence level of the bootstrap percentile intervals
after {cmd:plssem}, {cmd:plssemc}, {cmd:plssemmat} and {cmd:plssemcmat} (they
are recomputed from the stored replicates). After {cmd:plssem_mi} and
{cmd:plssemc_mi} the intervals stored by the estimation are exported; to change
their level, replay the command with {opt level()} first.

{phang}
{opt nopicture} does not insert the path diagram ({cmd:plssemplot, outermodel estimates})
in the {bf:Summary} sheet.

{phang}
{opt plotoptions(string)} specifies options for {helpb plssemplot}, e.g.
{cmd:plotoptions(style(smartpls) layout(tb))}.


{marker remarks}{...}
{title:Remarks}

{pstd}
The workbook contains the following sheets, in this order:

{phang2}
{bf:Summary}: title, estimation command, date of the export, Stata and
{cmd:plssem} versions, data file and number of observations; the model
specification (constructs, modes and indicators, with notes on single-item
constructs, interactions, repeated indicators and binary latent variables;
structural equations); the algorithm settings; the fit summary (R-squared,
the overall measures stored by the estimation command and those of
{cmd:estat fit}, such as the SRMR); the path diagram, to the right of the
tables.

{phang2}
{bf:Measurement}: outer loadings of the reflective blocks and outer weights of
all blocks, with their inference; reliability and convergent validity
(Cronbach's alpha, Dillon-Goldstein's rho_c, Dijkstra-Henseler's rho_A, AVE);
discriminant validity (Fornell-Larcker criterion, HTMT and HTMT2 from
{cmd:estat htmt}); cross-loadings; outer VIFs, computed within each block from
the indicator correlation matrix used in the estimation.

{phang2}
{bf:Structural} (if the model has a structural part): path coefficients with
their inference; R-squared, adjusted R-squared and redundancy; Cohen's
f-squared (from {cmd:estat f2}) and inner VIFs; direct, indirect and total
effects (as in {cmd:estat total}).

{phang2}
{bf:Statistics}, {bf:Scores} and {bf:Bootstrap}, if requested.

{pstd}
{it:Inference.} The tables of estimates have the columns Estimate, Std. err.,
t (or z), p-value and the confidence interval; a column is omitted when the
estimation does not provide it, and the note under the table says how each
quantity was obtained. With bootstrap, the standard errors are the bootstrap
ones, the intervals are percentile intervals (as in
{cmd:estat ci, type(percentile)}), the p-values of the path coefficients use
the normal distribution and those of the loadings and weights use the t
distribution with the degrees of freedom of {cmd:plssem}'s {opt loadpval}
option. Without bootstrap, the standard errors are the OLS ones and no
intervals are reported (with {cmd:plssemc}, standard errors are available only
with bootstrap). After {cmd:plssem_mi} and {cmd:plssemc_mi}, the pooled
quantities are exported as stored: with MI-Boot, Rubin's rules with the
Barnard-Rubin degrees of freedom (also exported, with the fraction of missing
information); with Boot-MI and weighted Boot-MI, bootstrap standard errors,
normal p-values and (weighted) percentile intervals. The reliability, validity,
effect-size and fit measures are not pooled by those commands and are not
exported.

{pstd}
{it:Multigroup analysis.} After a model fitted with {opt group()}, the results
of the global model are exported, with a note; the group comparisons are not
exported in this version.

{pstd}
{it:Path diagram.} The diagram is drawn with {helpb plssemplot} (with
{opt stars} when p-values are available), exported to a temporary PNG file
2,400 pixels wide and displayed 1,100 pixels wide (about 29 cm), anchored in
cell J3 of the {bf:Summary} sheet. If it cannot be drawn, the workbook is written anyway and
a note on the sheet says why.


{marker examples}{...}
{title:Examples}

{pstd}Setup{p_end}
{phang2}{cmd:. }{stata `"use ecsimobi"':use ecsimobi}{p_end}
{phang2}{cmd:. plssem (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5) (Quality < PERQ1-PERQ7) (Value > PERV1-PERV2), structural(Expectation Image, Quality Expectation, Value Expectation Quality, Satisfaction Value Quality Image Expectation, Complaints Satisfaction, Loyalty Complaints Satisfaction Image) wscheme(path) boot(500) seed(123)}{p_end}
{phang2}{it:({stata plssem_example plssem2excel_ecsi:click to run})}{p_end}

{pstd}Export the results{p_end}
{phang2}{cmd:. }{stata `"plssem2excel using ecsi_results, replace"':plssem2excel using ecsi_results, replace}{p_end}

{pstd}All the sheets, 90% intervals, two decimals, SmartPLS-style diagram{p_end}
{phang2}{cmd:. }{stata `"plssem2excel using ecsi_results, replace stats scores bootstrap level(90) digits(2) plotoptions(style(smartpls))"':plssem2excel using ecsi_results, replace stats scores bootstrap level(90) digits(2) plotoptions(style(smartpls))}{p_end}

{pstd}Add the latent variable scores to an existing workbook{p_end}
{phang2}{cmd:. }{stata `"plssem2excel using ecsi_results, modify scores"':plssem2excel using ecsi_results, modify scores}{p_end}

{pstd}Choose the file with the "Save as" window{p_end}
{phang2}{cmd:. }{stata `"plssem2excel, dialog"':plssem2excel, dialog}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:plssem2excel} stores the following in {cmd:r()}:

{synoptset 16 tabbed}{...}
{p2col 5 16 20 2: Macros}{p_end}
{synopt:{cmd:r(filename)}}full path of the workbook{p_end}
{synopt:{cmd:r(sheets)}}sheets written{p_end}
{p2colreset}{...}


{marker authors}{...}
{title:Authors}

{pstd} Sergio Venturini{break}
Department of Economics and Social Sciences{break}
Università Cattolica del Sacro Cuore, Italy{break}
{browse "mailto:sergio.venturini@unicatt.it":sergio.venturini@unicatt.it}{break}

{pstd} Mehmet Mehmetoglu{break}
Department of Psychology{break}
Norwegian University of Science and Technology{break}
{browse "mailto:mehmetm@svt.ntnu.no":mehmetm@svt.ntnu.no}{break}
{p_end}


{title:Also see}

{psee}
{helpb plssem}, {helpb plssemc}, {helpb plssem_mi}, {helpb plssemplot},
{helpb plssem postestimation}
{p_end}
