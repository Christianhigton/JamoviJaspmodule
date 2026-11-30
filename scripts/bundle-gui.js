// Development-only: refresh UI bundles in the isolated workspace profile.
const path = require('path');
const fs = require('fs');
const compiler = process.env.JAMOVI_COMPILER || 'C:/Users/fhigton/AppData/Local/R/win-library/4.3/jmvtools/node_modules/jamovi-compiler/index.js';
const browserify = require(path.join(path.dirname(compiler), 'node_modules/browserify'));
const yaml = require(path.join(path.dirname(compiler), 'node_modules/js-yaml'));
Promise.all(['enhancedAnova', 'enhancedRepeatedMeasuresAnova', 'enhancedAncova'].map(name => new Promise((resolve, reject) => {
    const target = path.join(__dirname, '../build/gui-profile/AppData/Roaming/jamovi/modules/jaspEnhancedAnova/ui', name + '.js');
    const stream = fs.createWriteStream(target);
    browserify(path.join(__dirname, '../jaspEnhancedAnova/build/js', name + '.src.js'), { standalone: 'module' })
        .bundle().on('error', reject).pipe(stream);
    stream.on('close', resolve);
}))).then(() => {
    const directory = path.join(__dirname, '../build/gui-profile/AppData/Roaming/jamovi/modules/jaspEnhancedAnova');
    const manifest = path.join(directory, 'jamovi-full.yaml');
    const metadata = yaml.load(fs.readFileSync(manifest, 'utf8'));
    for (const analysis of metadata.analyses) {
        const file = path.join(directory, 'ui', analysis.name + '.js');
        let code = fs.readFileSync(file, 'utf8');
        if (process.argv.includes('--test-hooks')) {
            code = code.replace('function syncDesign(ui) {', 'function syncDesign(ui) { globalThis.__jeTestUi = ui;');
            fs.writeFileSync(file, code);
        }
        analysis.uijs = code;
    }
    fs.writeFileSync(manifest, yaml.dump(metadata));
    console.log('Updated isolated GUI bundles and metadata');
}).catch(error => { console.error(error); process.exitCode = 1; });
