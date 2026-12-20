{smcl}
{* *! version 0.1.3  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{vieweralsosee "lavaan2plssem" "help lavaan2plssem"}{...}
{vieweralsosee "csem2plssem" "help csem2plssem"}{...}
{vieweralsosee "smartpls2plssem" "help smartpls2plssem"}{...}
{vieweralsosee "[SEM] Builder" "help sembuilder"}{...}
{viewerjumpto "Syntax" "sem2plssem##syntax"}{...}
{viewerjumpto "Description" "sem2plssem##description"}{...}
{viewerjumpto "Options" "sem2plssem##options"}{...}
{viewerjumpto "Translation rules" "sem2plssem##rules"}{...}
{viewerjumpto "Examples" "sem2plssem##examples"}{...}
{viewerjumpto "Stored results" "sem2plssem##results"}{...}
{viewerjumpto "Authors" "sem2plssem##authors"}{...}
{title:Title}

{p 4 18 2}
{hi:sem2plssem} {hline 2} Translate a diagram drawn in the SEM Builder into a {helpb plssem} command{p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 21 2}{cmd:sem2plssem} {cmd:using} {it:filename} [{cmd:,} {it:options}]

{p 4 4 2}{it:filename} is a diagram saved by the SEM Builder ({cmd:.stsem}); the extension may be omitted.{p_end}

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt run}}run the command{p_end}
{synopt:{opt plssemc}}produce a {helpb plssemc} command instead of {cmd:plssem}{p_end}
{synopt:{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)}}write the command to a do-file{p_end}
{synopt:{opt opt:ions(string)}}options appended to the command, e.g. {cmd:options(wscheme(path) boot(500))}{p_end}
{synopt:{opt nonotes}}do not report what is ignored from the diagram{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:sem2plssem} lets you draw a PLS-SEM model in Stata's SEM Builder ({help sembuilder}), save it, and obtain the
equivalent {helpb plssem} (or {helpb plssemc}) command. The diagram does not need to be estimated in the Builder:
only the drawing is used.{p_end}

{pstd}
The command is displayed (with a link that runs it) and returned in {cmd:r(cmd)}. Whatever in the diagram has no
counterpart in PLS-SEM (error terms, covariances, constraints, means, group settings) is ignored and listed in the
notes (unless {opt nonotes} is specified), together with the latent variables created by {cmd:sem2plssem} (see {help sem2plssem##rules:Translation rules}).{p_end}

{pstd}
The format of the {cmd:.stsem} files is not documented by StataCorp; {cmd:sem2plssem} reads the editing history
stored in the file and replays it. It has been developed with files saved by Stata 17 and 19.5. When the file contains an
action it does not recognize, {cmd:sem2plssem} stops with an error naming it: please send the file to the authors.
If the diagram was estimated in the Builder, the estimation command stored in the file is not used: the translation
always reflects the diagram as drawn.{p_end}


{marker options}{...}
{title:Options}

{phang}
{opt run} runs the command after displaying it. The variables of the model must be in the data in memory.

{phang}
{opt plssemc} produces a {helpb plssemc} command (consistent PLS) instead of a {helpb plssem} command.

{phang}
{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)} writes the command, preceded by the notes as comments, to a
do-file; the extension {cmd:.do} is added if {it:filename} has none.

{phang}
{opt options(string)} appends {it:string} to the options of the command, for the features that cannot be drawn,
e.g. {cmd:options(wscheme(path) boot(500) seed(123))}.

{phang}
{opt nonotes} does not report (nor write to the do-file of {cmd:saving()}) the notes on what is ignored from the
diagram (error terms, covariances, constraints, group settings, observed variables without paths). Warnings and the
notes on the latent variables created by {cmd:sem2plssem} (single-item and higher-order constructs) are always
reported.


{marker rules}{...}
{title:Translation rules}

{phang}
{bf:Blocks.} A latent variable with paths to observed variables is a reflective block, {cmd:(LV > x1 x2 ...)};
a latent variable with paths from observed variables is a formative block, {cmd:(LV < x1 x2 ...)}. An observed
variable is an indicator when all its paths go to, or come from, one latent variable only, and none of its paths
involves another observed variable.

{phang}
{bf:Structural model.} The paths among latent variables become the {cmd:structural()} option. Non-recursive models
(feedback loops, reciprocal paths) are allowed; {cmd:plssem} displays a warning.

{phang}
{bf:Observed variables in the structural model.} Any other observed variable with paths (e.g. a regression drawn
among observed variables) becomes a single-item construct named {cmd:LV_}{it:varname}, e.g. {cmd:(LV_mpg > mpg)};
the renamings are listed in the notes. The prefix is needed because {cmd:plssem} stores the scores of each latent
variable in a variable with the same name.

{phang}
{bf:Higher-order constructs.} A latent variable without indicators of its own that points to other latent variables
is a reflective higher-order construct: following the repeated indicators approach, its block contains the
indicators of all the latent variables it points to (recursively, for third-order constructs), in Mode A, and its
paths to them are part of the structural model.

{phang}
{bf:Errors.} No command is produced, and an error message explains why, when the diagram has no paths (e.g. only
covariances); when it has unnamed variables; when an observed variable is an indicator of more than one latent
variable; when a latent variable has both reflective indicators and observed variables pointing into it (a MIMIC
block, which PLS-SEM does not have: draw the causes as the formative block of a separate latent variable, or as
latent variables with one indicator each); when a latent variable has no indicators and does not point to other
latent variables (formative higher-order constructs are not supported); and for diagrams drawn in generalized SEM
(gsem) mode.

{phang}
{bf:Ignored.} Error terms, covariances, constraints (fixed coefficients, variances, means, intercepts), estimated
means and group settings are not part of a PLS-SEM model: they are listed in the notes and ignored. Use the
{cmd:group()} option of {cmd:plssem} for multigroup analyses.


{marker examples}{...}
{title:Examples}

{pstd}Display the command for a diagram saved as {cmd:mymodel.stsem}{p_end}
{phang2}{cmd:. }{stata `"sem2plssem using mymodel"':sem2plssem using mymodel}{p_end}

{pstd}Run it with bootstrap standard errors{p_end}
{phang2}{cmd:. }{stata `"use mydata"':use mydata}{p_end}
{phang2}{cmd:. }{stata `"sem2plssem using mymodel, run options(boot(500) seed(123))"':sem2plssem using mymodel, run options(boot(500) seed(123))}{p_end}

{pstd}Consistent PLS, command saved to a do-file{p_end}
{phang2}{cmd:. }{stata `"sem2plssem using mymodel, plssemc saving(mymodel_plsc.do, replace)"':sem2plssem using mymodel, plssemc saving(mymodel_plsc.do, replace)}{p_end}

{pstd}A regression drawn among observed variables (single-item constructs){p_end}
{phang2}{cmd:. }{stata `"sysuse auto"':sysuse auto}{p_end}
{phang2}{cmd:. }{stata `"generate weight2 = weight^2"':generate weight2 = weight^2}{p_end}
{phang2}{cmd:. }{stata `"sem2plssem using regress, run"':sem2plssem using regress, run}{p_end}
{pstd}where {cmd:regress.stsem} contains the paths weight -> mpg, weight2 -> mpg and foreign -> mpg; the command
produced is{p_end}
{phang2}{cmd:plssem (LV_mpg > mpg) (LV_weight > weight) (LV_weight2 > weight2) (LV_foreign > foreign), structural(LV_mpg LV_weight LV_weight2 LV_foreign)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:sem2plssem} stores the following in {cmd:r()}:

{synoptset 15 tabbed}{...}
{p2col 5 15 19 2: Macros}{p_end}
{synopt:{cmd:r(cmd)}}the {cmd:plssem} (or {cmd:plssemc}) command{p_end}
{synopt:{cmd:r(lvs)}}the latent variables of the command{p_end}
{synopt:{cmd:r(renamed)}}pairs {it:varname} {cmd:LV_}{it:varname} of the single-item constructs{p_end}
{synopt:{cmd:r(file)}}the diagram file{p_end}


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
