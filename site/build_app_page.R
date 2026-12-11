# Builds montecarlo.qmd: the shinylive app (app/app.R) with the package's R files embedded, so the
# Monte Carlo lab runs in the browser (webR) without installing the package. Run from site/.
hdr <- c(
"---",
"title: \"Monte Carlo lab\"",
"toc: false",
"page-layout: full",
"---",
"",
"Choose the inputs (any number, any labels), a technology, how heterogeneous the firms are, and the sample size. Each replication simulates a panel from that technology (firms solve their first-order conditions exactly, so the true firm-level elasticities and markups are known), estimates it with `translog_gmm()` and compares the estimates with the truth.",
"",
"Everything runs in your browser via [webR](https://docs.r-wasm.org/webr/latest/) — the first load downloads R (about 30 seconds), and a run with a few hundred firms and three replications takes about a minute. Nothing is sent to a server. The settings are written to the page URL, so a link to a run restores it.",
"",
"```{=html}",
"<script>",
"// mirror the app's bookmark query in this page's hash, and hand the hash back to the app when it loads",
"window.addEventListener('message', function (ev) { if (ev.data && ev.data.tl_bookmark) { history.replaceState(null, '', location.pathname + ev.data.tl_bookmark.replace(/^\\?/, '#')); } });",
"new MutationObserver(function (muts, obs) {",
"  var h = location.hash.replace(/^#/, ''); if (!h) { return; }",
"  document.querySelectorAll('iframe').forEach(function (f) {",
"    if (f.dataset.tlDone || !f.src) { return; }",
"    f.dataset.tlDone = '1';",
"    f.src = f.src.split('#')[0].split('?')[0] + '?' + h;",
"  });",
"}).observe(document.documentElement, { childList: true, subtree: true });",
"</script>",
"```",
"",
"```{shinylive-r}",
"#| standalone: true",
"#| viewerHeight: 1500",
"",
"## file: app.R",
readLines("app/app.R"))
body <- hdr
for (f in sort(list.files("../R", pattern = "\\.R$", full.names = TRUE))) {
  body <- c(body, "", paste0("## file: R/", basename(f)), readLines(f))
}
body <- c(body, "```", "")
writeLines(body, "montecarlo.qmd")
cat("montecarlo.qmd written:", length(body), "lines\n")
