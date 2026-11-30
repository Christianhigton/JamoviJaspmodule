/* Native design editor and factor suppliers. Cell assignments are keyed by
 * their level labels, so editing a design never silently reorders measurements. */
const canonical = value => JSON.stringify(value, (key, item) =>
    item && typeof item === 'object' && !Array.isArray(item)
        ? Object.keys(item).sort().reduce((result, key) => { result[key] = item[key]; return result; }, {}) : item);
const same = (a, b) => canonical(a) === canonical(b);
const combinations = values => values.reduce((all, value) =>
    all.concat([[value]], all.map(term => term.concat(value))), []);
const grid = factors => factors.reduce((rows, factor) => rows.flatMap(row =>
    factor.levels.map(level => row.concat(level))), [[]]);
const labels = factors => grid(factors).map(row => row.map((level, i) =>
    `${factors[i].label} = ${level}`).join('; '));
const set = (control, value) => {
    if (control && !same(control.value(), value)) control.setValue(value);
};

function syncDesign(ui) {
        if (this._syncingDesign) return;
        this._syncingDesign = true;
        try {
            const repeated = !!ui.repeatedMeasuresFactors;
            let within = [];
            if (repeated) {
                let factors = ui.repeatedMeasuresFactors.value() || [];
                // Existing saved analyses used text specifications and an ordered list.
                const legacySpec = ui.rmFactorSpec.value() || '';
                const legacyCells = ui.repeatedMeasuresCells.value() || [];
                const currentCells = ui.rmCells.value() || [];
                if (legacyCells.length && !currentCells.some(cell => cell.measure)) {
                    if (legacySpec.trim()) {
                        factors = legacySpec.split(';').map(part => {
                            const at = part.indexOf(':');
                            return { label: part.slice(0, at).trim(), levels: part.slice(at + 1).split(',').map(v => v.trim()) };
                        });
                    } else {
                        const levels = (ui.rmFactorLevels.value() || '').split(',').map(v => v.trim());
                        factors = [{ label: ui.rmFactorNames.value() || 'Time', levels }];
                    }
                    // Migrate only a complete, valid design. Invalid legacy inputs stay
                    // intact for the backend to diagnose instead of being reinterpreted.
                    if (factors.every(f => f.label && f.levels.length >= 2 && f.levels.every(Boolean)) && labels(factors).length === legacyCells.length) {
                        set(ui.repeatedMeasuresFactors, factors);
                        set(ui.rmCells, labels(factors).map((cell, i) => ({ cell, measure: legacyCells[i] })));
                        ui.repeatedMeasuresCells.setValue([]);
                        ui.rmFactorSpec.setValue('');
                    }
                }
                within = factors.map(f => f.label).filter(Boolean);
                const signature = JSON.stringify(factors);
                if (this._designSignature !== signature) {
                    this._designSignature = signature;
                    this.setCustomVariables(within.map(name => ({ name, measureType: 'nominal', dataType: 'text', levels: [] })));
                }
                // Options are initialized after the controls are constructed;
                // a cached factor signature alone cannot detect a reset cell list.
                if (factors.length && factors.every(f => f.levels && f.levels.length)) {
                    const existing = ui.rmCells.value() || [];
                    const old = new Map(existing.map(cell => [cell.cell, cell.measure]));
                    set(ui.rmCells, labels(factors).map(cell => ({ cell, measure: old.get(cell) || null })));
                }
            }
            const between = (repeated ? ui.betweenSubjectFactors : ui.fixedFactors).value() || [];
            const covariates = ui.covariates.value() || [];
            const factors = within.concat(between);
            if (ui.restrictedModels && ui.restrictedModelComparison && ui.restrictedModelComparisonReference) {
                const models = (ui.restrictedModels.value() || []).filter(model => (model.syntax || '').trim());
                if (models.length > 1 && ui.restrictedModelComparison.value() === 'complement')
                    set(ui.restrictedModelComparison, 'unconstrained');
                const comparison = ui.restrictedModelComparison.value();
                const references = models.map((model, i) => model.label || `H${i + 1}`);
                if (comparison && comparison !== 'none') references.push(comparison);
                if (references.length && !references.includes(ui.restrictedModelComparisonReference.value()))
                    set(ui.restrictedModelComparisonReference, comparison !== 'none' ? comparison : references[0]);
            }
            const allowed = new Set(factors);
            for (const name of ['simpleMainEffectFactor', 'simpleMainEffectModeratorFactorOne', 'simpleMainEffectModeratorFactorTwo',
                'descriptivePlotHorizontalAxis', 'descriptivePlotSeparateLines', 'descriptivePlotSeparatePlot',
                'barPlotHorizontalAxis', 'barPlotSeparatePlots', 'rainCloudHorizontalAxis', 'rainCloudSeparatePlots',
                'friedmanWithinFactor', 'friedmanBetweenFactor']) {
                const covariateAxis = name === 'descriptivePlotHorizontalAxis' && ui.modelTermsStructured && covariates.includes(ui[name]?.value());
                if (ui[name] && ui[name].value() && !allowed.has(ui[name].value()) && !covariateAxis) set(ui[name], '');
            }
            for (const name of ['postHocTerms', 'marginalMeanTerms', 'restrictedMarginalMeanTerms', 'customContrastTerms']) {
                if (ui[name] && ui[name].value())
                    set(ui[name], ui[name].value().filter(term => (Array.isArray(term) ? term : [term]).every(value => allowed.has(value))));
            }
            const withinTerms = combinations(within);
            if (ui.contrasts) {
                const existing = new Map((ui.contrasts.value() || []).map(row => [row.factor, row]));
                set(ui.contrasts, factors.map(factor => existing.get(factor) || { factor, type: 'none', syntax: '' }));
            }
            const betweenTerms = combinations(between).concat(covariates.map(value => [value]));
            const factorItems = utils.valuesToItems(factors, FormatDef.variable);
            const allTerms = combinations(factors);
            const names = ['contrastSupplier', ...Array.from({ length: 20 }, (_, i) => `factorSupplier${i + 1}`)];
            for (const name of names) if (ui[name]) set(ui[name], factorItems);
            if (ui.descriptiveCovariateSupplier)
                set(ui.descriptiveCovariateSupplier, utils.valuesToItems(factors.concat(covariates), FormatDef.variable));
            for (const name of ['postHocTermsSupplier', 'marginalMeanTermsSupplier', 'restrictedMarginalMeanTermsSupplier', 'customContrastTermsSupplier'])
                if (ui[name]) set(ui[name], utils.valuesToItems(allTerms, FormatDef.term));
            if (repeated) {
                set(ui.withinModelSupplier, utils.valuesToItems(within, FormatDef.variable));
                set(ui.betweenModelSupplier, utils.valuesToItems(between.concat(covariates), FormatDef.variable));
                if (ui.automaticModel.value()) {
                    set(ui.withinModelTerms, withinTerms);
                    set(ui.betweenModelTerms, betweenTerms);
                }
            } else {
                set(ui.modelSupplier, utils.valuesToItems(between.concat(covariates), FormatDef.variable));
                const target = ui.modelTermsStructured || ui.modelTerms;
                if (ui.modelTermsStructured && ui.modelTerms.value()) {
                    const known = new Set(between.concat(covariates));
                    const legacy = ui.modelTerms.value().split(/[,;\n\r]+/).map(term =>
                        term.trim().split(':').map(value => value.trim().replace(/`/g, '')));
                    if (legacy.every(term => term.length && term.every(value => known.has(value)))) {
                        if (!(target.value() || []).length) {
                            set(target, legacy);
                            set(ui.automaticModel, false);
                        }
                        set(ui.modelTerms, '');
                    }
                }
                if (ui.automaticModel.value()) set(target, betweenTerms);
            }
        } finally { this._syncingDesign = false; }
}

module.exports = {
    loaded(ui) {
        // Reserve space for 300px assignment targets in jamovi's default pane.
        // Native supplier grids default to equal columns, which clips a wider
        // target in the default pane. Reserve a larger share for assignments.
        if (typeof document !== 'undefined') {
            for (const source of document.querySelectorAll('.jmv-variable-supplier-base')) {
                source.parentElement.parentElement.style.gridTemplateColumns =
                    'minmax(160px, .6fr) auto minmax(320px, 1fr) auto';
                source.style.minWidth = '160px';
            }
        }
        syncDesign.call(this, ui);
    },
    updated(ui) { syncDesign.call(this, ui); },
    supplierUpdated(ui) { syncDesign.call(this, ui); }
};

// Export pure helpers for regression tests without needing the jamovi client.
module.exports.designHelpers = { combinations, grid, labels };
