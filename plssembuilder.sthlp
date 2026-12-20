{smcl}
{* *! version 0.2.2  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{vieweralsosee "plssemplot" "help plssemplot"}{...}
{vieweralsosee "sem2plssem" "help sem2plssem"}{...}
{vieweralsosee "lavaan2plssem" "help lavaan2plssem"}{...}
{viewerjumpto "Syntax" "plssembuilder##syntax"}{...}
{viewerjumpto "Description" "plssembuilder##description"}{...}
{viewerjumpto "Options" "plssembuilder##options"}{...}
{viewerjumpto "Remarks" "plssembuilder##remarks"}{...}
{viewerjumpto "Examples" "plssembuilder##examples"}{...}
{viewerjumpto "Stored results" "plssembuilder##results"}{...}
{viewerjumpto "Appendix: model file" "plssembuilder##format"}{...}
{viewerjumpto "Authors" "plssembuilder##authors"}{...}
{title:Title}

{p 4 21 2}
{hi:plssembuilder} {hline 2} Draw a PLS-SEM model in the web browser and estimate it with {helpb plssem}{p_end}


{marker syntax}{...}
{title:Syntax}

{pstd}Open the model builder (a new model, a saved model, or the model of the last estimation){p_end}

{p 8 21 2}{cmd:plssembuilder} [{cmd:using} {it:filename}] [{cmd:,} {opt last} {opt nowait} {opt timeout(#)} {opt nobrow:se} {opt brows:er(name)}]

{pstd}Wait for the next {bf:Estimate} of an open builder{p_end}

{p 8 21 2}{cmd:plssembuilder}{cmd:,} {opt sess:ion(sessionid)} [{opt timeout(#)}]

{pstd}Estimate a model saved by the builder{p_end}

{p 8 21 2}{cmd:plssembuilder}{cmd:,} {opt est:imate(filename)} [{opt norun}]

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Opening the builder}
{synopt:{cmd:using} {it:filename}}open a model saved by the builder{p_end}
{synopt:{opt last}}start from the model of the last {helpb plssem} or {helpb plssemc} estimation{p_end}
{synopt:{opt nowait}}open the builder without waiting for {bf:Estimate}{p_end}
{synopt:{opt timeout(#)}}stop waiting after {it:#} seconds; default: wait until Break{p_end}
{synopt:{opt nobrow:se}}write the page without opening it{p_end}
{synopt:{opt brows:er(name)}}open the page with this browser instead of the default one{p_end}
{syntab:Waiting and estimating}
{synopt:{opt sess:ion(sessionid)}}wait for the next {bf:Estimate} of the builder of this session{p_end}
{synopt:{opt est:imate(filename)}}estimate a model saved with {bf:Save model}{p_end}
{synopt:{opt norun}}with {opt estimate()}: show the command without running it{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:plssembuilder} opens a model builder for PLS-SEM, similar to Stata's SEM Builder, in the default web browser.
The builder is a self-contained web page: it needs no installation and works offline. Its list of variables
comes from the dataset in memory.{p_end}

{pstd}
After opening the builder, Stata waits for it. Draw the model (constructs, indicators, structural paths and the
estimation settings) and click {bf:Estimate} (Cmd+E on a Mac, Ctrl+E elsewhere): the page sends the model to
Stata, which checks it, writes the {cmd:plssem} or {cmd:plssemc} command and runs it; the results appear in the
Results window as usual. Stata then stops waiting, so that you can work with the results. To estimate again,
for example after changing the model, click {bf:Wait for the next estimation} in the Results window, then
{bf:Estimate} in the page. While Stata waits, it cannot run other commands; to stop waiting, click {bf:Stop}
in the page or press Break (Cmd+. on a Mac, Ctrl+Pause/Break on Windows, or the Break button in the toolbar).{p_end}

{pstd}
{bf:Stop} ends the session: if the model has unsaved changes, the page first offers to save them; then Stata
stops waiting. The page shows that the session is finished, with {bf:Close tab} ({bf:Resume} goes back to the
model). Safari asks whether to allow the downloads of a page opened from a file (the requests of {bf:Estimate}
and {bf:Stop}): allow them.{p_end}

{pstd}
{bf:Save model} saves the model to a file (JSON), like a {cmd:.stsem} file of the SEM Builder; it does not
estimate anything. {bf:Open model} in the page, or {cmd:plssembuilder using} in Stata, reopens it, and
{cmd:plssembuilder, estimate()} estimates it without opening the builder.{p_end}

{pstd}
The page sends the drawing as data, never as code: the command is written by Stata, which checks every name,
variable and setting before running anything. The command shown in the page is a preview of that command.{p_end}


{marker options}{...}
{title:Options}

{phang}
{cmd:using} {it:filename} opens the builder with a model saved earlier, also from another session or another
dataset. Variables that are not in the data in memory are listed in a note and flagged in the diagram.{p_end}

{phang}
{opt last} opens the builder with the model of the last {helpb plssem} or {helpb plssemc} estimation: blocks,
measurement modes, structural paths and options. Options with no box in the builder ({cmd:correlate()},
{cmd:nocleanup}) go to the extra options; {cmd:if} and {cmd:in} are not part of a model and are left out with a
note. Models with interaction terms or with indicators in more than one block (higher-order constructs) are not
supported yet.{p_end}

{phang}
{opt nowait} opens the builder without waiting; a link then starts waiting when you are ready to estimate.{p_end}

{phang}
{opt timeout(#)} stops waiting after {it:#} seconds without a request.{p_end}

{phang}
{opt nobrowse} writes the page into {cmd:c(tmpdir)} without opening it (and without waiting); its name is
displayed and returned in {cmd:r(page)}. In batch mode the page is never opened.{p_end}

{phang}
{opt browser(name)} opens the page with the browser {it:name}, for example {cmd:browser(Firefox)}, instead of the
default browser (on macOS the name of the application; on Windows and Linux the browser's command).{p_end}

{phang}
{opt session(sessionid)} waits for the next {bf:Estimate} of the builder opened with session id {it:sessionid}
(the link {bf:Wait for the next estimation} does this).{p_end}

{phang}
{opt estimate(filename)} estimates a model saved with {bf:Save model}; {opt norun} only shows the command, which
is returned in {cmd:r(cmd)}.{p_end}


{marker remarks}{...}
{title:Remarks}

{pstd}
{it:Drawing.} Drag variables from the list onto a construct to make them its indicators (select several with
Shift- or Cmd/Ctrl-click). A single variable dropped on empty canvas becomes a single-item construct named
{cmd:LV_}{it:varname}; several become a new construct. Double-click on the canvas adds a construct. Drag from the
edge of a construct to another construct to draw a structural path, or switch on the {bf:Path} tool. The
measurement mode (A, reflective; B, formative), the order of the indicators, ordinal indicators, a binary outcome
and the side of the indicator block are set in the right panel. {bf:Auto-layout} arranges the diagram as
{helpb plssemplot} does. The {bf:?} button lists the mouse and keyboard commands.{p_end}

{pstd}
{it:Settings.} The right panel has every option of {helpb plssem}: estimator (PLS or PLSc), weighting scheme,
initialization, convergence criterion, tolerance, iterations, standardization, raw sums, missing values,
correlations, bootstrap (500 replications by default, with a seed), output, and the multigroup analysis
({bf:MGA} button: the grouping variable, the test, its replications and seed, alpha, plot and unequal variances).
Only the options that differ from plssem's defaults are written, except {cmd:wscheme()}. Without structural
paths, {cmd:init(eigen)} is used, as {cmd:plssem} requires. The {bf:Extra options} box is appended to the
command; it must be a list of options ({it:name} or {it:name}{cmd:(}...{cmd:)}) without {cmd:;}, line breaks,
comments, macro characters ({cmd:`}, {cmd:$}) or braces.{p_end}

{pstd}
{it:Checks.} The page lists problems as you draw (a construct without indicators, invalid names, a non-recursive
structural model, ...) and does not send a model with errors. Stata checks the model again, reports every
problem at once, and runs nothing if there is one. Construct names must be valid Stata names and must not be the
names of variables in the data (as for {helpb plssem}, which stores the scores in variables named as the
constructs).{p_end}

{pstd}
{it:How the page reaches Stata.} {bf:Estimate} downloads a request file,
{cmd:plssem_}{it:sessionid}{cmd:_estimate.json}, to the browser's Downloads folder; Stata, waiting, looks for it
there and in the working directory twice a second, reads the most recent one, deletes the request files, and
runs the command from a temporary do-file in {cmd:c(tmpdir)}. {bf:Stop} sends a request of the same kind, which
makes Stata stop waiting. If your browser saves downloads elsewhere, or asks
where to save them, choose the Downloads folder or Stata's working directory.{p_end}

{pstd}
{it:Saving.} In Chrome and Edge, the first {bf:Save model} asks where to save the file and the following ones
overwrite it. Safari and Firefox save it to the Downloads folder (unless they are set to ask where to save each
file). A model file can be opened in the page with {bf:Open model}, or by dropping it on the page.{p_end}


{marker examples}{...}
{title:Examples}

{phang2}{cmd:. }{stata `"sysuse ecsimobi, clear"':sysuse ecsimobi, clear}{p_end}
{phang2}{cmd:. }{stata `"plssembuilder"':plssembuilder}{p_end}
{pstd}Draw the model and click {bf:Estimate}; to estimate again, click {bf:Wait for the next estimation}, then
{bf:Estimate}.{p_end}

{pstd}Reopen a saved model; start from the last estimation{p_end}
{phang2}{cmd:. }{stata `"plssembuilder using ecsimobi_model.json"':plssembuilder using ecsimobi_model.json}{p_end}
{phang2}{cmd:. }{stata `"plssem (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3), structural(Satisfaction Expectation)"':plssem (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3), structural(Satisfaction Expectation)}{p_end}
{phang2}{cmd:. }{stata `"plssembuilder, last"':plssembuilder, last}{p_end}

{pstd}Estimate a saved model, or only show its command{p_end}
{phang2}{cmd:. }{stata `"plssembuilder, estimate(ecsimobi_model.json)"':plssembuilder, estimate(ecsimobi_model.json)}{p_end}
{phang2}{cmd:. }{stata `"plssembuilder, estimate(ecsimobi_model.json) norun"':plssembuilder, estimate(ecsimobi_model.json) norun}{p_end}
{phang2}{cmd:. }{stata `"display r(cmd)"':display r(cmd)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:plssembuilder} stores the following in {cmd:r()}:

{synoptset 15 tabbed}{...}
{p2col 5 15 19 2: Macros}{p_end}
{synopt:{cmd:r(page)}}the page written in {cmd:c(tmpdir)} (opening the builder){p_end}
{synopt:{cmd:r(session)}}the session id{p_end}
{synopt:{cmd:r(cmd)}}the {cmd:plssem} (or {cmd:plssemc}) command, when a model was estimated{p_end}
{synopt:{cmd:r(dofile)}}the temporary do-file of the command{p_end}
{synopt:{cmd:r(lvs)}}the constructs{p_end}
{synopt:{cmd:r(jsonfile)}}the model file (with {opt estimate()}){p_end}

{pstd}
The results of the estimation are in {cmd:e()}.{p_end}


{marker format}{...}
{title:Appendix: the model file}

{pstd}
A model is saved as a JSON object (UTF-8) that can also be written or edited by hand. Keys not listed here are
ignored; a file with a larger {cmd:version} is refused.{p_end}

{p2colset 5 34 36 2}{...}
{p2col:{cmd:format}}{cmd:"plssembuilder"} (required){p_end}
{p2col:{cmd:version}}{cmd:1} (required){p_end}
{p2col:{cmd:session}}session id (letters, digits, {cmd:_}){p_end}
{p2col:{cmd:created}, {cmd:saved}}time stamps, {cmd:"2026-12-19T15:41:55"}{p_end}
{p2col:{cmd:dataset.name}, {cmd:dataset.vars}}dataset the model was drawn on (information){p_end}
{p2col:{cmd:settings.estimator}}{cmd:"plssem"} (default) or {cmd:"plssemc"}{p_end}
{p2col:{cmd:settings.wscheme}}{cmd:"path"} (default), {cmd:"centroid"}, {cmd:"factorial"}{p_end}
{p2col:{cmd:settings.init}}{cmd:"indsum"} (default), {cmd:"eigen"}{p_end}
{p2col:{cmd:settings.convcrit}}{cmd:"relative"} (default), {cmd:"square"}{p_end}
{p2col:{cmd:settings.tol}, {cmd:.maxiter}}numbers; defaults {cmd:1e-7} and {cmd:100}{p_end}
{p2col:{cmd:settings.scale}, {cmd:.rawsum}}{cmd:true}/{cmd:false}; defaults {cmd:true} and {cmd:false}{p_end}
{p2col:{cmd:settings.missing}, {cmd:.k}}{cmd:"none"} (default), {cmd:"mean"}, {cmd:"knn"}; {cmd:k} default {cmd:5}{p_end}
{p2col:{cmd:settings.robust}}{cmd:"none"} (default), {cmd:"spearman"}, {cmd:"mcd"}{p_end}
{p2col:{cmd:settings.boot}}{cmd:{c -(}"on": false, "reps": 500, "seed": null{c )-}}{p_end}
{p2col:{cmd:settings.group}}{cmd:{c -(}"on": false, "var": "", "method": "normal", "reps": 100, "seed": null, "alpha": 0.05, "plot": false, "unequal": false{c )-}};
{cmd:method}: {cmd:"normal"}, {cmd:"permutation"}, {cmd:"bootstrap"}{p_end}
{p2col:{cmd:settings.output}}{cmd:{c -(}"digits": 3, "header": true, "meastable": true, "discrimtable": true, "structtable": true, "loadpval": false, "stats": false, "excellink": true{c )-}}{p_end}
{p2col:{cmd:settings.extra}}extra options (text){p_end}
{p2col:{cmd:canvas}}{cmd:{c -(}"grid": 20, "show_grid": true, "snap": true{c )-}}{p_end}
{p2col:{cmd:constructs}}array of {cmd:{c -(}"name", "mode" ("A"/"B"), "indicators" [...], "ordinal" [...], "binary", "x", "y", "side"{c )-}}; the order is the order of the blocks in the command; without {cmd:x}, {cmd:y} the page lays the diagram out; {cmd:side}: {cmd:"auto"}, {cmd:"left"}, {cmd:"right"}, {cmd:"top"}, {cmd:"bottom"}{p_end}
{p2col:{cmd:paths}}array of {cmd:{c -(}"from": }{it:construct}{cmd:, "to": }{it:construct}{cmd:{c )-}}{p_end}
{p2col:{cmd:indicator_positions}}positions of the indicators moved by hand, {cmd:{c -(}"}{it:var}{cmd:": [x, y]{c )-}}{p_end}
{p2col:{cmd:request}, {cmd:request_id}}in the request files of {bf:Estimate} only: {cmd:"estimate"} or {cmd:"stop"}, and a number that orders the requests{p_end}
{p2colreset}{...}

{pstd}
A minimal model file:{p_end}

{phang2}{cmd:{c -(}"format": "plssembuilder", "version": 1,}{p_end}
{phang2}{cmd: "constructs": [{c -(}"name": "Expectation", "indicators": ["CUEX1", "CUEX2", "CUEX3"]{c )-},}{p_end}
{phang2}{cmd:                {c -(}"name": "Satisfaction", "indicators": ["CUSA1", "CUSA2", "CUSA3"]{c )-}],}{p_end}
{phang2}{cmd: "paths": [{c -(}"from": "Expectation", "to": "Satisfaction"{c )-}]{c )-}}{p_end}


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
