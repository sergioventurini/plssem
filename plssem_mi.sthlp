{smcl}
{* *! version 0.5.0  11Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{viewerjumpto "Syntax" "plssem_mi##syntax"}{...}
{viewerjumpto "Description" "plssem_mi##description"}{...}
{viewerjumpto "Options" "plssem_mi##options"}{...}
{viewerjumpto "Remarks" "plssem_mi##remarks"}{...}
{viewerjumpto "Examples" "plssem_mi##examples"}{...}
{viewerjumpto "Stored results" "plssem_mi##results"}{...}
{viewerjumpto "Authors" "plssem_mi##authors"}{...}
{viewerjumpto "References" "plssem_mi##references"}{...}
{title:Title}

{p 4 17 2}
{hi:plssem_mi} and {hi:plssemc_mi} {hline 2} Multiple imputation and bootstrap
inference for partial least squares structural equation modeling (PLS-SEM) and
consistent PLS-SEM (PLSc-SEM) with incomplete data


{marker syntax}{...}
{title:Syntax}

{p 8 12 2}
{cmd:plssem_mi} (LV1 > indblock1) (LV2 > indblock2) (...) {ifin}{cmd:,}
{opt met:hod(method)} [structural(LV2 LV1, ...) {it:{help plssem_mi##options_table:options}}]

{p 8 12 2}
{cmd:plssemc_mi} (LV1 > indblock1) (LV2 > indblock2) (...) {ifin}{cmd:,}
{opt met:hod(method)} [structural(LV2 LV1, ...) {it:{help plssem_mi##options_table:options}}]

{pstd}
Replay (redisplay, change the confidence level or, after {cmd:method(bootmi)},
switch to the weighted Boot-MI without re-estimating):

{p 8 12 2}
{cmd:plssem_mi} [{cmd:,} {opt met:hod(bootmi|wbootmi)} {opt l:evel(#)} {it:reporting_options}]

{p 8 12 2}
{cmd:plssemc_mi} [{cmd:,} {opt met:hod(bootmi|wbootmi)} {opt l:evel(#)} {it:reporting_options}]

{pstd}
The measurement and structural models are specified as in {helpb plssem}:
{cmd:>} for reflective (mode A) and {cmd:<} for formative (mode B) blocks.

{synoptset 28 tabbed}{...}
{marker options_table}{...}
{synopthdr}
{synoptline}
{syntab:Multiple imputation}
{p2coldent:* {opt met:hod(miboot)}}multiple imputation, then bootstrap within each imputed data set (MI-Boot){p_end}
{p2coldent:* {opt met:hod(bootmi)}}bootstrap of the incomplete data, then multiple imputation of each bootstrap sample (Boot-MI){p_end}
{p2coldent:* {opt met:hod(wbootmi)}}weighted Boot-MI{p_end}
{synopt:{opt add(#)}}number of imputations; default is {cmd:add(30)}{p_end}
{synopt:{opt burn:in(#)}}number of iterations of the chained-equations sampler; default is {cmd:burnin(20)}{p_end}
{synopt:{opt imp:method(pmm)}}predictive mean matching; the default{p_end}
{synopt:{opt imp:method(norm)}}Bayesian linear regression{p_end}
{synopt:{opt don:ors(#)}}size of the donor pool for {cmd:pmm}; default is {cmd:donors(10)}{p_end}
{synopt:{opt respect:order}}do not use downstream indicators to impute upstream ones{p_end}
{synopt:{opt pred:matrix(matname)}}user-supplied predictor matrix{p_end}
{synopt:{opt b:oot(#)}}number of bootstrap replicates; default is {cmd:boot(500)}{p_end}
{synopt:{opt s:eed(#)}}random-number seed{p_end}
{synopt:{opt l:evel(#)}}confidence level; default is {cmd:level(95)}{p_end}
{synopt:{opt inad:missible(replace)}}replace inadmissible bootstrap draws (MI-Boot); the default{p_end}
{synopt:{opt inad:missible(drop)}}discard inadmissible bootstrap draws (MI-Boot){p_end}
{synopt:{opt inad:missible(ignore)}}keep inadmissible bootstrap draws (MI-Boot){p_end}
{synopt:{opt adm:issible(converged)}}discard point fits only if the weights do not converge (as in plssemMI); the default{p_end}
{synopt:{opt adm:issible(all)}}discard point fits that fail any admissibility check{p_end}
{synopt:{opt nodots}}do not display progress dots{p_end}

{syntab:Model}
{synopt:{opt str:uctural(...)}}structural model, as in {helpb plssem}{p_end}
{synopt:{cmdab:w:scheme(}{it:scheme}{cmd:)}}weighting scheme ({cmd:centroid}, {cmd:factorial} or {cmd:path}); default is {cmd:path}{p_end}
{synopt:{cmd:init(}{it:method}{cmd:)}}initialization ({cmd:indsum} or {cmd:eigen}); default is {cmd:indsum}{p_end}
{synopt:{opt t:ol(#)}}tolerance; default is {cmd:1e-7}{p_end}
{synopt:{opt max:iter(#)}}maximum number of iterations; default is {cmd:100}{p_end}
{synopt:{cmdab:conv:crit(}{it:crit}{cmd:)}}convergence criterion ({cmd:relative} or {cmd:square}); default is {cmd:relative}{p_end}
{synopt:{cmdab:rob:ust(}{it:method}{cmd:)}}robust correlations ({cmd:spearman} or {cmd:mcd}){p_end}
{synopt:{opth ord:inal(varlist)}}ordinal indicators (requires {cmd:impmethod(pmm)}){p_end}
{synopt:{opt nosc:ale}}indicators are not standardized{p_end}
{synopt:{opt raw:sum}}latent scores as raw sums of the indicators ({cmd:plssem_mi} only){p_end}

{syntab:Reporting}
{synopt:{opt dig:its(#)}}number of decimal digits; default is {cmd:digits(3)}{p_end}
{synopt:{opt nohead:er}}suppress the header{p_end}
{synopt:{opt nomeas:table}}suppress the measurement model table{p_end}
{synopt:{opt nostruct:table}}suppress the structural model table{p_end}
{synopt:{opt loadp:val}}display the p-values of the loadings{p_end}
{synopt:{opt stat:s}}summary statistics of the indicators (observed values){p_end}
{synoptline}
{p 4 6 2}* {opt method()} is required.{p_end}
{p 4 6 2}{opt binary()}, interaction terms, {opt missing()}, {opt k()}, {opt group()},
{opt correlate()} and (with {cmd:plssemc_mi}) {opt rawsum} are not allowed.
The data must not be {helpb mi set}.{p_end}


{marker description}{...}
{title:Description}

{pstd}
{cmd:plssem_mi} (PLS-SEM) and {cmd:plssemc_mi} (consistent PLS, PLSc;
{help plssem_mi##DijkstraHenseler2015:Dijkstra and Henseler 2015}) estimate a
PLS-SEM model on data with missing values in the indicators. The commands work
on the original, incomplete data: the missing values are multiply imputed
internally by chained equations, and inference combines multiple imputation
and the bootstrap in one of three ways:

{phang2}
{bf:MI-Boot} ({cmd:method(miboot)}): the data are imputed {it:m} = {cmd:add()}
times; PLS(c) is fitted to each completed data set and bootstrapped
({cmd:boot()} draws); the results are pooled with Rubin's rules
({help plssem_mi##Rubin1987:Rubin 1987}).

{phang2}
{bf:Boot-MI} ({cmd:method(bootmi)}): {cmd:boot()} bootstrap samples are drawn
from the incomplete data; each sample is imputed {it:m} times, PLS(c) is fitted
to each completed data set and the estimates are averaged; inference is based
on the distribution of these averages
({help plssem_mi##SchomakerHeumann2018:Schomaker and Heumann 2018};
{help plssem_mi##Brandetal2019:Brand et al. 2019};
{help plssem_mi##BartlettHughes2020:Bartlett and Hughes 2020}).

{phang2}
{bf:weighted Boot-MI} ({cmd:method(wbootmi)}): as Boot-MI, with the bootstrap
replicates weighted according to the number of incomplete rows they contain
({help plssem_mi##Venturinietal:Venturini, Mehmetoglu, and Mittner, working paper}).

{pstd}
The commands are a Stata port of the core procedures of the R package
{bf:plssemMI} ({cmd:miboot_plsc()}, {cmd:bootmi_plsc()} and {cmd:wbootmi_plsc()}),
which relies on {bf:mice} ({help plssem_mi##vanBuurenGroothuis2011:van Buuren and Groothuis-Oudshoorn 2011})
and {bf:cSEM}; see {help plssem_mi##remarks:Remarks} for the details and for the
differences. Imputation, bootstrap and pooling are carried out in Mata.

{pstd}
The pooled loadings and path coefficients are stored in {cmd:e(b)} with their full
covariance matrix in {cmd:e(V)}, so that {helpb test}, {helpb lincom} and
{helpb nlcom} can be used after estimation. The latent variable scores, averaged
over imputations of the original data, are saved in variables named after the
latent variables.


{marker options}{...}
{title:Options}

{dlgtab:Multiple imputation}

{phang}
{opt method(miboot|bootmi|wbootmi)} chooses the inferential procedure; see
{help plssem_mi##description:Description}. It is required, because the
computational cost differs considerably: MI-Boot fits {it:m} x {cmd:boot()}
models, while Boot-MI imputes {cmd:boot()} x {it:m} data sets.

{phang}
{opt add(#)} sets the number of imputations {it:m}: of the original data
(MI-Boot) or of each bootstrap sample (Boot-MI). The default is 30.

{phang}
{opt burnin(#)} sets the number of iterations (sweeps over the incomplete
variables) of the chained-equations sampler ({cmd:maxit} in {bf:mice}). The
default is 20.

{phang}
{opt impmethod(pmm|norm)} selects the imputation model of each incomplete
indicator: predictive mean matching ({cmd:pmm}, the default) or Bayesian linear
regression ({cmd:norm}); see {help plssem_mi##remarks_imp:Imputation}.

{phang}
{opt donors(#)} sets the number of closest observed cases from which
{cmd:pmm} draws the imputed value. The default is 10.

{phang}
{opt respectorder} builds a construct-aware predictor matrix: the indicators
of a latent variable are not used to impute the indicators of the latent
variables from which it can be reached through the structural model. Latent
variables that are not connected by a directed path keep predicting each other.
If the structural model is non-recursive the option is ignored (with a
warning). By default every indicator is used to impute every other indicator.

{phang}
{opt predmatrix(matname)} specifies the predictor matrix directly: a square
Stata matrix whose rows and columns are named after the indicators (in any
order), with element ({it:j}, {it:k}) equal to 1 if indicator {it:k} is used to
impute indicator {it:j} and 0 otherwise. The diagonal is ignored.
{opt predmatrix()} overrides {opt respectorder}.

{phang}
{opt boot(#)} sets the number of bootstrap replicates: the draws within each
imputed data set (MI-Boot) or the bootstrap samples of the incomplete data
(Boot-MI). The default is 500.

{phang}
{opt seed(#)} sets the random-number seed. For MI-Boot the seed is set before
imputing and the bootstrap of the {it:i}th imputed data set uses seed
{it:#} + {it:i}; for Boot-MI the seed is set once before the bootstrap loop.
Whether or not {opt seed()} is specified, the state of the random-number
generator at the start is saved in {cmd:e(rngstate)}.

{phang}
{opt level(#)} sets the confidence level; see {helpb level}.

{phang}
{opt inadmissible(replace|drop|ignore)} determines how the inadmissible
bootstrap draws of MI-Boot are handled (see
{help plssem_mi##remarks_adm:Admissibility}): they are replaced by new draws
(the default; after 10 x {cmd:boot()} replacements the remaining draws are
dropped with a warning), dropped or kept.

{phang}
{opt admissible(converged|all)} determines which point fits are discarded: the
fits of the imputed data sets (MI-Boot), of the imputed bootstrap samples
(Boot-MI) and of the imputations used for the latent scores. With
{cmd:converged} (the default, the rule of the R code of {bf:plssemMI}) a fit is
discarded only when the weights do not converge; with {cmd:all} when any of the
five admissibility checks fails. The bootstrap draws of MI-Boot are
always checked for admissibility (see {opt inadmissible()}). See
{help plssem_mi##remarks_adm:Admissibility}.

{phang}
{opt nodots} suppresses the progress dots (one per imputation for MI-Boot, one
per bootstrap sample for Boot-MI; a red {cmd:x} marks a failure).

{dlgtab:Model}

{phang}
{opt structural()}, {opt wscheme()}, {opt init()}, {opt tol()}, {opt maxiter()},
{opt convcrit()}, {opt robust()}, {opt ordinal()}, {opt noscale} and
{opt rawsum} are as in {helpb plssem}, and their defaults are those of
{cmd:plssem}/{cmd:plssemc}. With {opt rawsum} the latent scores are the
(unstandardized) raw sums of the indicators; it is not allowed with
{cmd:plssemc_mi}, because the consistent correction assumes weights
proportional to the loadings.

{dlgtab:Reporting}

{phang}
{opt digits()}, {opt noheader}, {opt nomeastable}, {opt nostructtable} and
{opt loadpval} are as in {helpb plssem}. {opt stats} displays summary
statistics of the observed values of the indicators, including the number of
missing values.


{marker remarks}{...}
{title:Remarks}

{pstd}
Remarks are presented under the following headings:

{phang2}{help plssem_mi##remarks_imp:Imputation}{p_end}
{phang2}{help plssem_mi##remarks_miboot:MI-Boot}{p_end}
{phang2}{help plssem_mi##remarks_bootmi:Boot-MI and weighted Boot-MI}{p_end}
{phang2}{help plssem_mi##remarks_adm:Admissibility}{p_end}
{phang2}{help plssem_mi##remarks_scores:Latent variable scores}{p_end}
{phang2}{help plssem_mi##remarks_r:Relationship with the R package plssemMI}{p_end}

{marker remarks_imp}{...}
{title:Imputation}

{pstd}
The missing values are imputed by chained equations as in the R function
{cmd:mice()} of {bf:mice} version 3.20: each incomplete indicator is
initialized with random draws from its observed values; then, for
{cmd:burnin()} iterations, the incomplete indicators are imputed in turn
(in the order in which they appear in the model) from a linear regression on
the current values of their predictors. Before each regression, predictors with
(nearly) zero variance, with an absolute correlation of 0.99 or more with the
variable to impute, or (nearly) collinear with other predictors are excluded,
as in {bf:mice}. The regression parameters are drawn from their posterior
distribution (sigma^2 from a scaled inverse chi-squared distribution, the
coefficients from a normal distribution centered at the OLS estimate).
With {cmd:norm} the imputed value is the linear prediction based on the drawn
parameters plus a normal error; with {cmd:pmm} the missing cases are predicted
with the drawn coefficients and the observed cases with the OLS coefficients,
and the imputed value is the observed value of one of the {cmd:donors()}
closest observed cases, chosen at random (type-1 matching). {cmd:pmm} thus
imputes only values that occur in the data, which suits ordinal indicators.

{pstd}
The {it:m} chains are independent. The imputations are kept in memory: the data
in memory are not modified, apart from the latent variable scores.

{marker remarks_miboot}{...}
{title:MI-Boot}

{pstd}
Let theta_i be the estimates from the {it:i}th imputed data set and U_i the
covariance matrix of its {cmd:boot()} bootstrap replicates. Imputations whose
fit fails or is inadmissible are discarded; with {it:m}* successful imputations
(stored in {cmd:e(m_eff)}), the point estimate is the mean of the theta_i, the
within-imputation variance Ubar is the mean of the U_i, the between-imputation
variance B is the sample variance of the theta_i, and the total variance is
T = Ubar + (1 + 1/{it:m}*)B. {cmd:e(V)} is the full matrix T; standard errors,
degrees of freedom, confidence intervals and fractions of missing information
are computed parameter by parameter: the degrees of freedom are
({it:m}* - 1)[1 + Ubar/((1 + 1/{it:m}*)B)]^2 (at least 1; infinite if B = 0,
stored as missing), the interval is based on the t distribution and
FMI = (1 + 1/{it:m}*)B/T. p-values use the same t distribution.

{marker remarks_bootmi}{...}
{title:Boot-MI and weighted Boot-MI}

{pstd}
Each bootstrap sample is drawn from the rows of the incomplete data, so that the
missing-data pattern travels with the rows. Each sample is imputed {it:m} times
and the estimates from its successful fits are averaged. Samples in which an
indicator is never observed, or whose fits all fail, are discarded; the number
of samples used is stored in {cmd:e(B_eff)}. The point estimate is the mean of
the bootstrap averages, the standard errors are their standard deviations,
{cmd:e(V)} is their covariance matrix and the confidence interval is the
percentile interval (sample quantiles as R's {cmd:quantile()} with its default
definition, i.e. linear interpolation between order statistics). p-values are
based on the normal distribution with the bootstrap standard errors, so that
they need not agree exactly with the percentile intervals.

{pstd}
The weighted Boot-MI
({help plssem_mi##Venturinietal:Venturini, Mehmetoglu, and Mittner, working paper})
uses the same replicates. If w_b is the number of rows of
bootstrap sample {it:b} with at least one missing value (set to 1 if it is 0),
the replicates are weighted by n/w_b, normalized to sum to 1; the point estimate
is the weighted mean, {cmd:e(V)} is the unbiased weighted covariance matrix
(as R's {cmd:cov.wt(..., method = "unbiased")}) and the confidence interval uses
weighted quantiles computed as by {cmd:wtd.quantile(..., normwt = TRUE)} of the R
package {bf:Hmisc} ({help plssem_mi##Harrell2026:Harrell 2026}).
After {cmd:method(bootmi)}, typing {cmd:plssem_mi, method(wbootmi)} (or
{cmd:plssemc_mi, method(wbootmi)}) computes the weighted results from the stored
replicates without re-estimating, and {cmd:method(bootmi)} switches back.

{marker remarks_adm}{...}
{title:Admissibility}

{pstd}
A fit is admissible when it passes the five checks of {cmd:verify()} in the
R package {bf:cSEM}: the weights converged, no loading exceeds 1 in absolute
value, the construct correlation matrix is positive semidefinite, no
reliability exceeds 1 and the model-implied indicator correlation matrix is
positive semidefinite. By default, as in the R code of {bf:plssemMI}, a point
fit (the fit of an imputed data set in MI-Boot or of an imputed bootstrap
sample in Boot-MI) is discarded only when its weights do not converge; with
{cmd:admissible(all)} the inadmissible point fits are discarded as well. The
discarded fits are counted in {cmd:e(n_failed_plsc)}. Inadmissible bootstrap draws in MI-Boot
are handled according to {opt inadmissible()} and counted, by imputation, in
{cmd:e(n_failed_boot)}. With PLSc in small samples inadmissible solutions are
not rare: discarding them, as {cmd:admissible(all)} does for the point fits and
{opt inadmissible()} for the bootstrap draws, makes the results conditional on
admissibility, and the counts above show how much was discarded. When many fits
are inadmissible, typically because of loadings at the boundary (Heywood cases),
the two rules can give noticeably different estimates: {cmd:admissible(all)}
truncates the distribution of the estimates at the admissible region, while
{cmd:admissible(converged)} averages inadmissible solutions in. Comparing the
two is a simple sensitivity analysis.

{marker remarks_scores}{...}
{title:Latent variable scores}

{pstd}
The scores saved in the variables named after the latent variables are averages
over imputations of the original data: for MI-Boot over the successful fits of
the {it:m} imputed data sets; for Boot-MI and the weighted Boot-MI, whose
bootstrap samples cannot provide scores for the original rows, over {it:m}
additional imputations of the original data, carried out after the bootstrap
loop (so that the estimates are the same whether or not the scores are
computed). As in {cmd:plssem}, the scores of each fit are standardized
(raw sums with {opt rawsum}), and they are averaged as they are: the averaged
scores have mean zero but a variance that may be slightly smaller than 1.
{helpb predict} and the {cmd:plssem} postestimation commands are not available
after {cmd:plssem_mi} and {cmd:plssemc_mi}.

{marker remarks_r}{...}
{title:Relationship with the R package plssemMI}

{pstd}
The procedures follow {cmd:miboot_plsc()}, {cmd:bootmi_plsc()} and
{cmd:wbootmi_plsc()}, with the following differences:

{phang2}
o results do not coincide draw by draw with those of R, because the random-number
generators differ; they agree in distribution;{p_end}
{phang2}
o PLS and PLSc are fitted with the {cmd:plssem}/{cmd:plssemc} algorithm and
defaults (e.g. tolerance 1e-7 rather than cSEM's 1e-5);{p_end}
{phang2}
o point fits are discarded, as in R, only when the weights do not converge;
{cmd:admissible(all)} discards the inadmissible ones as well;{p_end}
{phang2}
o bootstrap samples of Boot-MI whose fits all fail are discarded, and the
counts w_b stay aligned with the remaining samples;{p_end}
{phang2}
o the outer weights are pooled as in R but stored separately
({cmd:e(outerweights)}, {cmd:e(ow_se)}, {cmd:e(ow_ci)}), not in {cmd:e(b)}.{p_end}


{marker examples}{...}
{title:Examples}

    {hline}
{pstd}Setup: ECSI data with about 10% of missing values in the indicators of
three latent variables{p_end}
{phang2}{cmd:. sysuse ecsimobi, clear}{p_end}
{phang2}{cmd:. set seed 2026}{p_end}
{phang2}{cmd:. foreach v of varlist CUEX1-CUEX3 IMAG1-IMAG5 PERV1-PERV2 {c -(}}{p_end}
{phang2}{cmd:  2.   quietly replace `v' = . if runiform() < .1}{p_end}
{phang2}{cmd:  3. {c )-}}{p_end}

{pstd}MI-Boot with PLS-SEM: 10 imputations, 200 bootstrap draws each{p_end}
{phang2}{cmd:. plssem_mi (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5) (Quality > PERQ1-PERQ7) (Value > PERV1-PERV2), structural(Expectation Image, Quality Expectation, Value Expectation Quality, Satisfaction Value Quality Image Expectation, Complaints Satisfaction, Loyalty Complaints Satisfaction Image) method(miboot) add(10) boot(200) seed(101)}{p_end}

{pstd}Tests on the pooled estimates{p_end}
{phang2}{cmd:. test [Satisfaction]Image = [Satisfaction]Quality}{p_end}
{phang2}{cmd:. nlcom [Loyalty]Satisfaction + [Loyalty]Complaints*[Complaints]Satisfaction}{p_end}

{pstd}Redisplay with 90% confidence intervals{p_end}
{phang2}{cmd:. plssem_mi, level(90)}{p_end}

{pstd}Boot-MI: 100 bootstrap samples, 5 imputations each, construct-aware
predictor matrix ({cmd:plssemc_mi} has the same syntax; note that with these
data the PLSc solution is inadmissible even without missing values, so that most
PLSc fits would be discarded){p_end}
{phang2}{cmd:. plssem_mi (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5) (Quality > PERQ1-PERQ7) (Value > PERV1-PERV2), structural(Expectation Image, Quality Expectation, Value Expectation Quality, Satisfaction Value Quality Image Expectation, Complaints Satisfaction, Loyalty Complaints Satisfaction Image) method(bootmi) add(5) boot(100) respectorder seed(102)}{p_end}

{pstd}Weighted Boot-MI from the same replicates{p_end}
{phang2}{cmd:. plssem_mi, method(wbootmi)}{p_end}
    {hline}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:plssem_mi} and {cmd:plssemc_mi} store the following in {cmd:e()}:

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(m)}}number of imputations ({cmd:add()}){p_end}
{synopt:{cmd:e(B)}}number of bootstrap replicates ({cmd:boot()}){p_end}
{synopt:{cmd:e(m_eff)}}number of successful imputations (MI-Boot){p_end}
{synopt:{cmd:e(B_eff)}}number of successful bootstrap samples (Boot-MI){p_end}
{synopt:{cmd:e(n_failed_plsc)}}number of failed or inadmissible point fits{p_end}
{synopt:{cmd:e(n_paths)}}number of path coefficients{p_end}
{synopt:{cmd:e(level)}}confidence level{p_end}
{synopt:{cmd:e(burnin)}}iterations of the chained-equations sampler{p_end}
{synopt:{cmd:e(donors)}}donor pool size ({cmd:pmm}){p_end}
{synopt:{cmd:e(seed)}}seed, if specified{p_end}
{synopt:{cmd:e(tolerance)}}tolerance{p_end}
{synopt:{cmd:e(maxiter)}}maximum number of iterations{p_end}

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:plssem_mi} or {cmd:plssemc_mi}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(method)}}{cmd:miboot}, {cmd:bootmi} or {cmd:wbootmi}{p_end}
{synopt:{cmd:e(impmethod)}}{cmd:pmm} or {cmd:norm}{p_end}
{synopt:{cmd:e(admissible_rule)}}{cmd:converged} or {cmd:all} ({opt admissible()}){p_end}
{synopt:{cmd:e(inadmissible)}}handling of inadmissible bootstrap draws{p_end}
{synopt:{cmd:e(respectorder)}}{cmd:respectorder}, if specified{p_end}
{synopt:{cmd:e(predmatrix)}}name of the predictor matrix, if specified{p_end}
{synopt:{cmd:e(rngstate)}}random-number state at the start{p_end}
{synopt:{cmd:e(lvs)}}latent variables{p_end}
{synopt:{cmd:e(mvs)}}indicators{p_end}
{synopt:{cmd:e(reflective)}}reflective latent variables{p_end}
{synopt:{cmd:e(formative)}}formative latent variables{p_end}
{synopt:{cmd:e(struct_spec)}}structural model as specified{p_end}
{synopt:{cmd:e(wscheme)}}weighting scheme{p_end}
{synopt:{cmd:e(init)}}initialization method{p_end}
{synopt:{cmd:e(convcrit)}}convergence criterion{p_end}
{synopt:{cmd:e(consistent)}}{cmd:consistent} for {cmd:plssemc_mi}{p_end}
{synopt:{cmd:e(properties)}}{cmd:b V}{p_end}

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}pooled loadings and path coefficients{p_end}
{synopt:{cmd:e(V)}}pooled covariance matrix of {cmd:e(b)}{p_end}
{synopt:{cmd:e(ci)}}confidence limits (2 x K){p_end}
{synopt:{cmd:e(pvalues)}}p-values{p_end}
{synopt:{cmd:e(df_mi)}}degrees of freedom (MI-Boot; missing = infinite){p_end}
{synopt:{cmd:e(fmi)}}fractions of missing information (MI-Boot){p_end}
{synopt:{cmd:e(n_failed_boot)}}inadmissible bootstrap draws, by imputation (MI-Boot){p_end}
{synopt:{cmd:e(loadings)}}pooled loadings (indicators x latent variables){p_end}
{synopt:{cmd:e(pathcoef)}}pooled path coefficients{p_end}
{synopt:{cmd:e(outerweights)}}pooled outer weights{p_end}
{synopt:{cmd:e(ow_se)}}standard errors of the outer weights{p_end}
{synopt:{cmd:e(ow_ci)}}confidence limits of the outer weights{p_end}
{synopt:{cmd:e(loadings_breps)}}bootstrap replicates of the loadings (Boot-MI){p_end}
{synopt:{cmd:e(pathcoef_breps)}}bootstrap replicates of the path coefficients (Boot-MI){p_end}
{synopt:{cmd:e(ow_breps)}}bootstrap replicates of the outer weights (Boot-MI){p_end}
{synopt:{cmd:e(boot_w)}}number of incomplete rows of each bootstrap sample (Boot-MI){p_end}
{synopt:{cmd:e(adj_meas)}}adjacency matrix of the measurement model{p_end}
{synopt:{cmd:e(adj_struct)}}adjacency matrix of the structural model{p_end}
{synopt:{cmd:e(indstats)}}summary statistics of the indicators ({opt stats}){p_end}

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}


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

{marker BartlettHughes2020}{...}
{phang}
Bartlett, J. W., and Hughes, R. A. 2020. Bootstrap inference for multiple
imputation under uncongeniality and misspecification.
{it:Statistical Methods in Medical Research} 29: 3533-3546.

{marker Brandetal2019}{...}
{phang}
Brand, J., van Buuren, S., le Cessie, S., and van den Hout, W. 2019. Combining
multiple imputation and bootstrap in the analysis of cost-effectiveness trial
data. {it:Statistics in Medicine} 38: 210-220.

{marker DijkstraHenseler2015}{...}
{phang}
Dijkstra, T. K., and Henseler, J. 2015. Consistent partial least squares path
modeling. {it:MIS Quarterly} 39: 297-316.

{marker Harrell2026}{...}
{phang}
Harrell, F. E., Jr. 2026. {it:Hmisc: Harrell Miscellaneous}. R package version 5.3-2.

{marker MehmetogluVenturini2021}{...}
{phang}
Mehmetoglu, M., and Venturini, S. 2021.
{it:Structural Equation Modelling with Partial Least Squares Using Stata and R}.
CRC Press.

{marker Rubin1987}{...}
{phang}
Rubin, D. B. 1987. {it:Multiple Imputation for Nonresponse in Surveys}. New York:
Wiley.

{marker SchomakerHeumann2018}{...}
{phang}
Schomaker, M., and Heumann, C. 2018. Bootstrap inference when using multiple
imputation. {it:Statistics in Medicine} 37: 2252-2266.

{marker Venturinietal}{...}
{phang}
Venturini, S., Mehmetoglu, M., and Mittner, M. Multiple imputation in partial
least squares structural equation modeling: A methodological proposal and
simulation-based evaluation. Working paper.

{marker vanBuurenGroothuis2011}{...}
{phang}
van Buuren, S., and Groothuis-Oudshoorn, K. 2011. mice: Multivariate imputation by
chained equations in R. {it:Journal of Statistical Software} 45(3): 1-67.
{p_end}
