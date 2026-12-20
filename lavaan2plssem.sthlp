{smcl}
{* *! version 0.1.1  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{vieweralsosee "csem2plssem" "help csem2plssem"}{...}
{vieweralsosee "sem2plssem" "help sem2plssem"}{...}
{vieweralsosee "smartpls2plssem" "help smartpls2plssem"}{...}
{viewerjumpto "Syntax" "lavaan2plssem##syntax"}{...}
{viewerjumpto "Description" "lavaan2plssem##description"}{...}
{viewerjumpto "Options" "lavaan2plssem##options"}{...}
{viewerjumpto "Translation rules" "lavaan2plssem##rules"}{...}
{viewerjumpto "Examples" "lavaan2plssem##examples"}{...}
{viewerjumpto "Stored results" "lavaan2plssem##results"}{...}
{viewerjumpto "Authors" "lavaan2plssem##authors"}{...}
{title:Title}

{p 4 21 2}
{hi:lavaan2plssem} {hline 2} Translate a model written in lavaan syntax into a {helpb plssem} command{p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 21 2}{cmd:lavaan2plssem} {cmd:using} {it:filename} [{cmd:,} {it:options}]

{p 8 21 2}{cmd:lavaan2plssem}{cmd:,} {opt mod:el(string)} [{it:options}]

{p 4 4 2}{it:filename} is a text file containing the model; with {opt model()} the statements are separated by
{cmd:;}.{p_end}

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt mod:el(string)}}the model, instead of a file{p_end}
{synopt:{opt run}}run the command{p_end}
{synopt:{opt plssemc}}produce a {helpb plssemc} command instead of {cmd:plssem}{p_end}
{synopt:{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)}}write the command to a do-file{p_end}
{synopt:{opt opt:ions(string)}}options appended to the command, e.g. {cmd:options(wscheme(path) boot(500))}{p_end}
{synopt:{opt nonotes}}do not report what is ignored from the model{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:lavaan2plssem} translates a model written in the syntax of the R package {bf:lavaan} into the equivalent
{helpb plssem} (or {helpb plssemc}) command. The same syntax is used by the R package {bf:cSEM} and by other
programs, so that a PLS-SEM model specified for them can be estimated in Stata. Only the model is translated; to
translate a call to {cmd:cSEM::csem()} together with its estimation settings, use {helpb csem2plssem}.{p_end}

{pstd}
The command is displayed (with a link that runs it) and returned in {cmd:r(cmd)}. Whatever in the model has no
counterpart in PLS-SEM (covariances, intercepts, thresholds, defined parameters, constraints, modifiers) is ignored
and listed in the notes (unless {opt nonotes} is specified), together with the latent variables created by
{cmd:lavaan2plssem} (see {help lavaan2plssem##rules:Translation rules}).{p_end}


{marker options}{...}
{title:Options}

{phang}
{opt model(string)} gives the model directly; statements are separated by {cmd:;}, e.g.
{cmd:model(F =~ x1 + x2 + x3; G =~ y1 + y2; G ~ F)}. Either {cmd:using} or {opt model()} must be specified.

{phang}
{opt run} runs the command after displaying it. The variables of the model must be in the data in memory.

{phang}
{opt plssemc} produces a {helpb plssemc} command (consistent PLS) instead of a {helpb plssem} command.

{phang}
{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)} writes the command, preceded by the notes as comments, to a
do-file; the extension {cmd:.do} is added if {it:filename} has none.

{phang}
{opt options(string)} appends {it:string} to the options of the command, e.g.
{cmd:options(wscheme(path) boot(500) seed(123))}.

{phang}
{opt nonotes} does not report (nor write to the do-file of {cmd:saving()}) the notes on what is ignored from the
model. The notes on the latent variables created by {cmd:lavaan2plssem} (single-item and higher-order constructs)
and on interactions are always reported.


{marker rules}{...}
{title:Translation rules}

{phang}
{bf:Lexical rules.} As in lavaan: comments start with {cmd:#} or {cmd:!}; statements are separated by new lines or
{cmd:;}; a line without an operator continues the previous statement (e.g. after a trailing {cmd:+}). Two names
separated only by a space are an error (lavaan would join them into one name).

{phang}
{bf:Blocks.} {cmd:LV =~ x1 + x2 + x3} is a reflective block, {cmd:(LV > x1 x2 x3)}; {cmd:LV <~ x1 + x2} is a
formative block, {cmd:(LV < x1 x2)}. Several statements for the same latent variable are merged, and a left-hand
side may list several latent variables ({cmd:A + B =~ ...}). The blocks follow the order in which the latent
variables appear in the measurement statements.

{phang}
{bf:Structural model.} {cmd:Y ~ A + B} becomes {cmd:structural(Y A B)}; several statements for the same dependent
variable are merged.

{phang}
{bf:Observed variables in the structural model.} An observed variable on either side of {cmd:~} becomes a
single-item construct named {cmd:LV_}{it:varname}, e.g. {cmd:(LV_mpg > mpg)}; the renamings are listed in the
notes. The prefix is needed because {cmd:plssem} stores the scores of each latent variable in a variable with the
same name.

{phang}
{bf:Higher-order constructs.} A latent variable whose indicators are all latent variables
({cmd:H =~ A + B}) is a reflective higher-order construct: following the repeated indicators approach, its block
contains the indicators of {cmd:A} and {cmd:B} (recursively, for third-order constructs), in Mode A, and its paths
to them are part of the structural model.

{phang}
{bf:Interactions.} {cmd:A.B} (cSEM's notation) and {cmd:A:B} (lavaan's) in a regression become {cmd:A*B} in
{cmd:structural()}. {cmd:plssem} builds the interaction with the product-indicator approach (all products of the
indicators of the two latent variables, which must be standardized). Interactions of more than two variables and
quadratic terms ({cmd:A.A}) are not supported.

{phang}
{bf:Modifiers.} Fixed values, labels, start values and group-specific values ({cmd:0.8*x1}, {cmd:NA*x1},
{cmd:a*x1}, {cmd:start(0.5)*x1}, {cmd:c(a,b)*x1}, {cmd:equal("...")*x1}) are dropped and listed; the variables
are kept.

{phang}
{bf:Ignored.} Covariances and variances ({cmd:~~}), intercepts ({cmd:~ 1}), thresholds ({cmd:|}), scaling factors
({cmd:~*~}), defined parameters ({cmd::=}) and constraints ({cmd:==}, {cmd:<}, {cmd:>}, {cmd::~}) are not part of
a PLS-SEM model: they are listed in the notes and ignored.

{phang}
{bf:Errors.} No command is produced, and an error message names the statement, when a latent variable has both
reflective indicators and observed variables regressed on it (a MIMIC block, which PLS-SEM does not have: specify
the causes as the formative block of a separate latent variable, or as latent variables with one indicator each);
when the indicators of a higher-order construct are formative ({cmd:H <~ A + B}); when an observed variable is an
indicator of more than one latent variable, or is both an indicator and a variable of a regression; when a latent
variable has both observed and latent variables on the right-hand side of {cmd:=~}, or is defined with both
{cmd:=~} and {cmd:<~}; when a name is not a valid Stata name; for model blocks ({cmd:group: 1}, {cmd:level: 1}: a
PLS-SEM model is the same in all groups, use the {cmd:group()} option of {cmd:plssem}); and for unknown operators.


{marker examples}{...}
{title:Examples}

{pstd}The ECSI model, written in a text file {cmd:ecsi.txt}{p_end}
{phang2}{cmd:Expectation =~ CUEX1 + CUEX2 + CUEX3}{p_end}
{phang2}{cmd:Satisfaction =~ CUSA1 + CUSA2 + CUSA3}{p_end}
{phang2}{cmd:Complaints =~ CUSCO}{p_end}
{phang2}{cmd:Loyalty =~ CUSL1 + CUSL2 + CUSL3}{p_end}
{phang2}{cmd:Image =~ IMAG1 + IMAG2 + IMAG3 + IMAG4 + IMAG5}{p_end}
{phang2}{cmd:Quality <~ PERQ1 + PERQ2 + PERQ3 + PERQ4 + PERQ5 + PERQ6 + PERQ7}{p_end}
{phang2}{cmd:Value =~ PERV1 + PERV2}{p_end}
{phang2}{cmd:Expectation ~ Image}{p_end}
{phang2}{cmd:Quality ~ Expectation}{p_end}
{phang2}{cmd:Value ~ Expectation + Quality}{p_end}
{phang2}{cmd:Satisfaction ~ Value + Quality + Image + Expectation}{p_end}
{phang2}{cmd:Complaints ~ Satisfaction}{p_end}
{phang2}{cmd:Loyalty ~ Complaints + Satisfaction + Image}{p_end}

{phang2}{cmd:. }{stata `"use ecsimobi"':use ecsimobi}{p_end}
{phang2}{cmd:. }{stata `"lavaan2plssem using ecsi.txt, run"':lavaan2plssem using ecsi.txt, run}{p_end}

{pstd}A small model given directly, consistent PLS with bootstrap{p_end}
{phang2}{cmd:. }{stata `"lavaan2plssem, model(F =~ f1 + f2 + f3; G =~ g1 + g2; G ~ F) plssemc options(boot(500) seed(123))"':lavaan2plssem, model(F =~ f1 + f2 + f3; G =~ g1 + g2; G ~ F) plssemc options(boot(500) seed(123))}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:lavaan2plssem} stores the following in {cmd:r()}:

{synoptset 15 tabbed}{...}
{p2col 5 15 19 2: Macros}{p_end}
{synopt:{cmd:r(cmd)}}the {cmd:plssem} (or {cmd:plssemc}) command{p_end}
{synopt:{cmd:r(lvs)}}the latent variables of the command{p_end}
{synopt:{cmd:r(renamed)}}pairs {it:varname} {cmd:LV_}{it:varname} of the single-item constructs{p_end}
{synopt:{cmd:r(file)}}the model file (empty with {opt model()}){p_end}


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
