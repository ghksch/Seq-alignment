// Builds sequence-alignment-check.html: one self-contained file (CSS, JS and fonts inlined)
// that works when opened by double-click. Run: npm run build
const fs = require('fs');
const path = require('path');
const src = path.join(__dirname, 'src');
const read = (f) => fs.readFileSync(path.join(src, f), 'utf8');
let html = read('index.html');
const css = read('styles.css').replace(/url\((fonts\/[^)]+\.woff2)\)/g, (m, f) =>
  'url(data:font/woff2;base64,' + fs.readFileSync(path.join(src, f)).toString('base64') + ')');
html = html.replace('<link rel="stylesheet" href="styles.css">', () => '<style>\n' + css + '\n</style>');
for (const f of ['core.js', 'sample.js', 'app.js']) {
  const js = read(f);
  if (/<\/script/i.test(js)) throw new Error(f + ' contains </script>, which would break inlining');
  html = html.replace('<script src="' + f + '"></script>', () => '<script>\n' + js + '\n</script>');
}
if (/src="\w+\.js"|href="styles\.css"|url\(fonts\//.test(html)) throw new Error('Something was not inlined');
if (/https?:\/\/(?!www\.w3\.org)/.test(html)) throw new Error('The build must not load anything from the internet');
fs.writeFileSync(path.join(__dirname, 'sequence-alignment-check.html'), html);
console.log('Wrote sequence-alignment-check.html (' + Math.round(html.length / 1024) + ' KB)');
