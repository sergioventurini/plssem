{smcl}
{* *! version 0.1.0  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssem postestimation" "help plssem postestimation"}{...}
{viewerjumpto "Syntax" "plssemplot##syntax"}{...}
{viewerjumpto "Description" "plssemplot##description"}{...}
{viewerjumpto "Options" "plssemplot##options"}{...}
{viewerjumpto "Path diagrams" "plssemplot##diagrams"}{...}
{viewerjumpto "Examples" "plssemplot##examples"}{...}
{viewerjumpto "Authors" "plssemplot##authors"}{...}
{title:Title}

{p 4 18 2}
{hi:plssemplot} {hline 2} Graph results from {helpb plssem} (path diagrams, loadings plots, etc.){p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 21 2}{cmd:plssemplot} [{cmd:,} {help plssemplot##plssemplotopts:options}]

{pstd}Path diagrams

{p 8 21 2}{cmd:plssemplot,} {cmdab:in:nermodel} [{help plssemplot##diagopts:diagram_options}]

{p 8 21 2}{cmd:plssemplot,} {cmdab:out:ermodel} [{help plssemplot##diagopts:diagram_options}]

{synoptset 20 tabbed}{...}
{marker plssemplotopts}{...}
{synopthdr}
{synoptline}
{synopt:{cmdab:in:nermodel}}path diagram of the structural (inner) model{p_end}
{synopt:{cmdab:out:ermodel}}path diagram of the full model: latent variables and their indicators{p_end}
{synopt:{opth st:ats(syntax##description_of_varlist:varname)}}produce the scatterplot matrix for the indicators of the selected
 latent variables{p_end}
{synopt:{cmdab:sc:ores}}produce the scatterplot matrix of the latent variables scores{p_end}
{synopt:{cmdab:c:rossloadings}}plot the model's cross loadings{p_end}
{synopt:{cmdab:l:oadings}}plot the model's outer loadings{p_end}
{synopt:{cmdab:outerw:eights}}plot the model's outer weights convergence path{p_end}
{synoptline}

{synoptset 28 tabbed}{...}
{marker diagopts}{...}
{synopthdr:diagram_options}
{synoptline}
{syntab:Style}
{synopt:{opt sty:le(classic|smartpls)}}visual style; default is {cmd:style(classic)}{p_end}
{synopt:{opt mono}}greyscale version of {cmd:style(smartpls)}{p_end}
{synopt:{opt lay:out(lr|tb)}}orientation: left to right (default) or top to bottom{p_end}
{synopt:{opt nocomp:act}}strict layering (one column per path length){p_end}
{synopt:{opt lvs(namelist)}}draw only these latent variables, their indicators and the paths among them{p_end}

{syntab:Estimates}
{synopt:{opt est:imates}}show path coefficients and R-squared values ({cmd:outermodel}: also loadings and outer weights){p_end}
{synopt:{opt pv:alues}}show the p-values of the path coefficients in parentheses; implies {cmd:estimates}{p_end}
{synopt:{opt star:s}}mark the path coefficients with significance stars; implies {cmd:estimates}{p_end}
{synopt:{opt starl:evels(numlist)}}thresholds for the stars; default is {cmd:starlevels(.1 .05 .01)}{p_end}
{synopt:{opt dig:its(#)}}number of decimals; default is {cmd:digits(3)}{p_end}
{synopt:[{cmd:no}]{opt pathw:idth}}arrow width proportional to |coefficient|{p_end}
{synopt:[{cmd:no}]{opt nsd:ashed}}non-significant paths dashed grey, marked "(ns)"{p_end}
{synopt:[{cmd:no}]{opt lead:ingzero}}{cmd:0.543} instead of {cmd:.543}{p_end}

{syntab:Text and colours}
{synopt:{opt labs:ize(textsizestyle)}}size of the names of latent variables and indicators{p_end}
{synopt:{opt ests:ize(textsizestyle)}}size of the estimates{p_end}
{synopt:{opt abb:rev(#)}}abbreviate the names to # characters{p_end}
{synopt:{opth lvc:olor(colorstyle)}}fill colour of the latent variables{p_end}
{synopt:{opth lvlc:olor(colorstyle)}}outline colour of the latent variables{p_end}
{synopt:{opth mvc:olor(colorstyle)}}fill colour of the indicators{p_end}
{synopt:{opth mvlc:olor(colorstyle)}}outline colour of the indicators{p_end}
{synopt:{opth arr:owcolor(colorstyle)}}colour of the arrows{p_end}
{synopt:{it:twoway_options}}{cmd:title()}, {cmd:note()}, {cmd:name()}, {cmd:saving()}, {cmd:xsize()}, {cmd:ysize()}, ...{p_end}
{synoptline}

{marker description}{...}
{title:Description}

{pstd}
{cmd:plssemplot} graphs the results of the immediately preceding {helpb plssem} or
{helpb plssemc} command. The path diagrams ({cmd:innermodel} and {cmd:outermodel}) are also
available after {helpb plssem_mi} and {helpb plssemc_mi}.


{marker options}{...}
{title:Options}

{phang}
{opt plssemplot, crossloadings} provides bar plots of the loadings of indicators for not only
their respective but all the other latent variables (i.e. cross loadings).

{phang}
{opt plssemplot, innermodel} draws the path diagram of the structural (inner) part of the
model: the latent variables and the paths among them. See {help plssemplot##diagrams:Path diagrams}.

{phang}
{opt plssemplot, loadings} provides a bar plot of the loadings of indicators for their respective
latent variables.

{phang}
{opt plssemplot, outermodel} draws the path diagram of the whole model: the latent variables,
their indicators and the structural paths. See {help plssemplot##diagrams:Path diagrams}.

{phang}
{opt plssemplot, outerweights} produces a diagram showing the evolution over time of the
outer weights for the estimated  model. This diagram is useful for assessing convergence of
the estimation algorithm.

{phang}
{opt plssemplot, scores} provides the scatterplot matrix of the scores for the
latent variables defined in the PLS-SEM model.

{phang}
{opt plssemplot, stats(LV)} provides the scatterplot matrix for the indicators in
the block defining the latent variable {cmd:LV}.


{marker diagrams}{...}
{title:Path diagrams}

{pstd}
{it:Layout.} Exogenous latent variables are on the left and the paths flow to the right
({cmd:layout(tb)}: from top to bottom). The latent variables are arranged in columns with a
layered (Sugiyama-type) algorithm: the columns follow the longest path from the exogenous
variables, the order within each column minimizes the number of crossing arrows, and arrows
spanning several columns are routed around the other shapes. By default two adjacent columns
are merged when the paths between them form simple chains; the paths inside a merged column are
then drawn as short vertical (horizontal with {cmd:layout(tb)}) arrows. This keeps models with
long causal chains compact (the ECSI model takes four columns instead of seven); {cmd:nocompact}
gives the strict layering. Non-recursive models are allowed: the paths of a cycle are drawn, a
reciprocal pair as two parallel arrows.

{pstd}
In {cmd:outermodel} each block of indicators is drawn on one side of its latent variable, as a
column (left or right) or a row (top or bottom); the side is chosen to avoid the structural
arrows and the other blocks (by default: exogenous variables on the left, final ones on the right,
the others above or below). Reflective (mode A) blocks have arrows from the latent variable to the
indicators, formative (mode B) blocks the opposite. Without a structural model the latent
variables are placed on a grid.

{pstd}
The canvas size and the text size are derived from the size of the drawing, so that large models
get a larger graph rather than smaller text; for very large models {cmd:lvs()} draws a part of the
model. With {cmd:layout(tb)} models with many exogenous variables can become very wide.

{pstd}
{it:Styles.} {cmd:style(classic)} is monochrome and meant for publication: white shapes with black
outlines, R-squared values ({cmd:R² = .672}) under the endogenous latent variables, path coefficients
next to their arrows, loadings and weights in italics. With {cmd:estimates} its defaults are
{cmd:pathwidth nsdashed noleadingzero}. {cmd:style(smartpls)} mimics the diagrams of SmartPLS:
light blue latent variables with the R-squared inside, yellow indicators, estimates centred on the
arrows; its defaults are {cmd:nopathwidth nonsdashed leadingzero}. An explicit option always
overrides the style default; specifying both members of a pair is an error. Without
{cmd:estimates}, arrows have a common width and are solid unless {cmd:pathwidth} or {cmd:nsdashed}
is specified.

{pstd}
{it:Estimates and significance.} With {cmd:estimates} the diagram shows the path coefficients,
the R-squared values and, in {cmd:outermodel}, the loadings (reflective blocks) or the outer weights
(formative blocks). p-values come from {cmd:e(struct_table)} (bootstrap p-values when the model was
fitted with {cmd:boot()}); after {helpb plssemc} without bootstrap they are not available, and
{cmd:pvalues}, {cmd:stars} and {cmd:nsdashed} are ignored with a note. A path is non-significant
when p >= .05. Negative coefficients are shown by their sign only, so dashed always means
non-significant. With {cmd:stars} the thresholds are stated in a note under the graph.

{pstd}
{it:Text sizes.} {cmd:labsize()} and {cmd:estsize()} accept the Stata text sizes ({cmd:vsmall},
{cmd:small}, {cmd:medium}, ...), a relative size (a number), a size in points ({cmd:10pt}) or a
multiple of the automatic size ({cmd:*1.5}). Sizes larger than the automatic ones enlarge the shapes
and the spacing, so that text never overflows; smaller sizes keep the shapes.

{pstd}
{it:Special cases.} Single-indicator constructs are drawn with their indicator (loading 1).
Interactions specified with {cmd:*} are drawn as ordinary latent variables (named after the two
interacting variables) measured by the product indicators, with an arrow to the dependent variable.
Higher-order constructs estimated with the repeated indicators approach are drawn with their own
copy of the repeated indicators, as in SmartPLS. After {helpb plssem_mi} and {helpb plssemc_mi}
R-squared values are not shown (they are not stored) and the p-values come from {cmd:e(pvalues)}.

{marker examples}{...}
{title:Examples}

    {hline}
{pstd}Setup{p_end}
{phang2}{cmd:. }{stata `"sysuse workout2, clear"':sysuse workout2, clear}{p_end}

{pstd}Model estimation{p_end}
{phang2}{cmd:. }{stata `"plssem (Attractive > face sexy) (Appearance > body appear attract) (Muscle > muscle strength endur) (Weight > lweight calories cweight), structural(Appearance Attractive, Muscle Appearance, Weight Appearance)"':plssem (Attractive > face sexy) (Appearance > body appear attract) (Muscle > muscle strength endur) (Weight > lweight calories cweight), structural(Appearance Attractive, Muscle Appearance, Weight Appearance)}{p_end}

{pstd}Outer weights evolution{p_end}
{phang2}{cmd:. }{stata `"plssemplot, outerweights"':plssemplot, outerweights}{p_end}

{pstd}Scatterplot matrix for indicators related to a specific latent variable{p_end}
{phang2}{cmd:. }{stata `"plssemplot, stats(Appearance)"':plssemplot, stats(Appearance)}{p_end}

{pstd}Scatterplot matrix of latent variable scores{p_end}
{phang2}{cmd:. }{stata `"plssemplot, scores"':plssemplot, scores}{p_end}

{pstd}Plot of loadings and cross-loadings{p_end}
{phang2}{cmd:. }{stata `"plssemplot, loadings"':plssemplot, loadings}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, crossloadings"':plssemplot, crossloadings}{p_end}

{pstd}Path diagrams{p_end}
{phang2}{cmd:. }{stata `"plssemplot, innermodel"':plssemplot, innermodel}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, innermodel estimates"':plssemplot, innermodel estimates}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, outermodel estimates"':plssemplot, outermodel estimates}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, outermodel estimates style(smartpls)"':plssemplot, outermodel estimates style(smartpls)}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, outermodel estimates layout(tb) title("Workout model")"':plssemplot, outermodel estimates layout(tb) title("Workout model")}{p_end}

{pstd}Significance from bootstrap{p_end}
{phang2}{cmd:. }{stata `"plssem (Attractive > face sexy) (Appearance > body appear attract) (Muscle > muscle strength endur) (Weight > lweight calories cweight), structural(Appearance Attractive, Muscle Appearance, Weight Appearance) boot(200) seed(123)"':plssem (Attractive > face sexy) (Appearance > body appear attract) (Muscle > muscle strength endur) (Weight > lweight calories cweight), structural(Appearance Attractive, Muscle Appearance, Weight Appearance) boot(200) seed(123)}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, outermodel stars"':plssemplot, outermodel stars}{p_end}
{phang2}{cmd:. }{stata `"plssemplot, innermodel pvalues style(smartpls) estsize(small)"':plssemplot, innermodel pvalues style(smartpls) estsize(small)}{p_end}

    {hline}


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


{marker references}{...}
{title:References} 

{marker MehmetogluVenturini2021}{...}
{phang}
Mehmetoglu, M., and Venturini, S. 2021. {it:Structural Equation Modelling with Partial Least Squares Using Stata and R}. CRC Press
