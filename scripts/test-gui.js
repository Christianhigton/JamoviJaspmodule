const assert = require('assert');
global.utils = { valuesToItems: (values, format) => values.map(value => ({ value, format })) };
global.FormatDef = { variable: 'variable', term: 'term' };
const handlers = require('../jaspEnhancedAnova/jamovi/js/design');
const control = initial => ({ current: initial, value() { return this.current; }, setValue(value) { this.current = value; } });
function ui() {
    return Object.fromEntries(Object.entries({
        repeatedMeasuresFactors: [{ label: 'Time', levels: ['Pre', 'Post'] }],
        rmCells: null, withinModelTerms: null, betweenModelTerms: null,
        rmFactorSpec: '', repeatedMeasuresCells: [], rmFactorLevels: 'Pre,Post', rmFactorNames: 'Time',
        betweenSubjectFactors: ['Group'], covariates: [], automaticModel: true,
        withinModelSupplier: [], betweenModelSupplier: [], simpleMainEffectFactor: '',
        simpleMainEffectModeratorFactorOne: '', postHocTerms: [], postHocTermsSupplier: [],
        factorSupplier1: []
    }).map(([name, value]) => [name, control(value)]));
}
const context = { setCustomVariables(values) { this.custom = values; } };
const view = ui();
handlers.loaded.call(context, view);
assert.deepEqual(view.rmCells.value(), [{ cell: 'Time = Pre', measure: null }, { cell: 'Time = Post', measure: null }]);
// jamovi initializes options after constructing controls: null must be repaired
// even if the factor signature has already been seen.
view.rmCells.setValue(null); handlers.updated.call(context, view);
assert.equal(view.rmCells.value().length, 2);
view.rmCells.value()[0].measure = 'pre'; view.rmCells.value()[1].measure = 'post';
view.repeatedMeasuresFactors.setValue([{ label: 'Time', levels: ['Post', 'Pre'] }]);
handlers.updated.call(context, view);
assert.deepEqual(view.rmCells.value().map(cell => cell.measure), ['post', 'pre']);
view.simpleMainEffectModeratorFactorOne.setValue('Group');view.postHocTerms.setValue([['Time'], ['Group']]);
view.betweenSubjectFactors.setValue([]);handlers.updated.call(context, view);
assert.equal(view.simpleMainEffectModeratorFactorOne.value(), '');
assert.deepEqual(view.postHocTerms.value(), [['Time']]);
assert.deepEqual(handlers.designHelpers.grid([{label:'A',levels:['a','b']},{label:'B',levels:['c','d']}]),
    [['a','c'],['a','d'],['b','c'],['b','d']]);
console.log('GUI design initialization, cell identity, factor removal, and multifactor ordering passed.');
const ancova = Object.fromEntries(Object.entries({fixedFactors:['Group','Context'],covariates:['Age'],automaticModel:true,
    modelTerms:'Group, Age, Group:Age',modelTermsStructured:null,modelSupplier:[],descriptiveCovariateSupplier:[],
    descriptivePlotHorizontalAxis:'Age'}).map(([name,value])=>[name,control(value)]));
handlers.loaded.call(context,ancova);
assert.equal(ancova.modelTerms.value(),'');assert.equal(ancova.automaticModel.value(),false);
assert.deepEqual(ancova.modelTermsStructured.value(),[['Group'],['Age'],['Group','Age']]);
assert.equal(ancova.descriptivePlotHorizontalAxis.value(),'Age');
assert.equal(ancova.descriptiveCovariateSupplier.value().length,3);
console.log('ANCOVA legacy migration, manual terms, and covariate plot supplier passed.');
