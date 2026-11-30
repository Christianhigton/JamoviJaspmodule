"""Acceptance checks against the isolated jamovi window.

Run bundle-gui.js --test-hooks before launching the test profile. The hooks are
added only to that workspace profile; production builds contain none of them.
"""
from pathlib import Path
import sys, json, time

root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'build/python'))
sys.stdout.reconfigure(encoding='utf8')
from playwright.sync_api import sync_playwright

out=root/'build/acceptance';out.mkdir(exist_ok=True)
def wait_for(predicate, page, seconds=12):
    until=time.monotonic()+seconds
    while time.monotonic()<until:
        result=predicate()
        if result:return result
        page.wait_for_timeout(150)
    raise AssertionError('Timed out waiting for jamovi acceptance condition')

with sync_playwright() as p:
    browser=p.chromium.connect_over_cdp('http://127.0.0.1:9222')
    deadline=time.monotonic()+30;page=None
    while time.monotonic()<deadline:
        page=next((candidate for candidate in browser.contexts[0].pages if not candidate.is_closed() and 'gui-data' in candidate.title()),None)
        if page:break
        time.sleep(.15)
    assert page,'The isolated synthetic-data session did not open.'
    page.set_default_timeout(6000)
    errors=[];page.on('pageerror',lambda error:errors.append(error.message))
    def open_analysis(label):
        page.keyboard.press('Escape')
        page.get_by_text('JASP Enhanced ANOVA',exact=True).filter(visible=True).click()
        name='enhancedRepeatedMeasuresAnova' if label.startswith('Repeated') else 'enhancedAncova' if label=='ANCOVA' else 'enhancedAnova'
        page.locator(f'button[data-ns="jaspEnhancedAnova"][data-name="{name}"]').filter(visible=True).click()
        repeated=label.startswith('Repeated')
        identity='!!__jeTestUi.repeatedMeasuresFactors' if repeated else '!!__jeTestUi.modelTermsStructured' if label=='ANCOVA' else '!!__jeTestUi.dependent && !__jeTestUi.modelTermsStructured'
        return wait_for(lambda:next((frame for frame in page.frames if frame.evaluate(
            '!!window.__jeTestUi && '+identity) and frame.frame_element().is_visible()),None),page)
    def tag_controls(frame):
        frame.evaluate('''() => { for(const [name,control] of Object.entries(__jeTestUi))
            if(control.el?.setAttribute) control.el.setAttribute('data-je-control',name); }''')
    def assignment_width(frame,name):
        dimensions=frame.evaluate('''name=>{const r=__jeTestUi[name].el.getBoundingClientRect();
            return {width:r.width,right:r.right,viewport:innerWidth};}''',name)
        assert dimensions['width']>=300,dimensions
        assert dimensions['right']<=dimensions['viewport'],dimensions
        return dimensions
    def results_with(text,heading=None):
        for frame in page.frames:
            if frame.evaluate('!!window.__jeTestUi'):continue
            body=frame.locator('body').inner_text()
            if text in body and (heading is None or body.startswith(heading)):return frame
        return None

    rm=open_analysis('Repeated Measures ANOVA')
    wait_for(lambda:rm.evaluate('(__jeTestUi.rmCells.value() || []).length === 2'),page)
    tag_controls(rm)
    # Exercise the real factor editor with keyboard input.
    inputs=rm.locator('[data-je-control="repeatedMeasuresFactors"] input[type=text]')
    for index,value in [(1,'Pre'),(2,'Middle'),(3,'Post')]:
        inputs.nth(index).fill(value);inputs.nth(index).press('Enter')
    wait_for(lambda:rm.evaluate('JSON.stringify(__jeTestUi.repeatedMeasuresFactors.value()[0].levels) === JSON.stringify(["Pre","Middle","Post"])'),page)
    tag_controls(rm)
    # Measurements are assigned through actual drag-and-drop targets.
    for name in ['Pre score','Middle score','Post score']:
        source=rm.get_by_text(name,exact=True).filter(visible=True)
        target=rm.locator('[data-je-control="rmCells"]').get_by_text('Drag a measurement here',exact=True).filter(visible=True).first
        source.drag_to(target)
    wait_for(lambda:rm.evaluate('__jeTestUi.rmCells.value().every(cell=>!!cell.measure)'),page)
    rm.evaluate('''() => { __jeTestUi.betweenSubjectFactors.setValue(['Group']);__jeTestUi.covariates.setValue(['Age']); }''')
    wait_for(lambda:results_with('complete subjects'),page)
    rm.locator('[data-je-control="repeatedMeasuresFactors"]').scroll_into_view_if_needed()
    page.screenshot(path=str(out/'rm-wider-inputs.png'))
    rm.get_by_text('Simple Main Effects',exact=True).click();tag_controls(rm)
    rm_width=assignment_width(rm,'simpleMainEffectFactor')
    # Exercise virtual-factor and between-factor selectors through the GUI.
    supplier=rm.locator('[data-je-control="factorSupplier5"]')
    supplier.get_by_text('Time',exact=True).drag_to(rm.locator('[data-je-control="simpleMainEffectFactor"]'))
    supplier.get_by_text('Group',exact=True).drag_to(rm.locator('[data-je-control="simpleMainEffectModeratorFactorOne"]'))
    rm.get_by_text('Effect size estimates',exact=True).filter(visible=True).click()
    result=wait_for(lambda:results_with('Separate error'),page)
    assert 'Group = Control' in result.locator('body').inner_text()
    assert 'Group = Treatment' in result.locator('body').inner_text()
    rm.get_by_text('Pool error terms',exact=True).filter(visible=True).click()
    result=wait_for(lambda:results_with('Pooled error'),page)
    assert 'NaN' not in result.locator('body').inner_text()
    assert 'Define repeated-measures factors' not in result.locator('body').inner_text()
    assert 'Assumptions:' not in result.locator('body').inner_text()
    result.get_by_text('Simple Main Effects',exact=True).scroll_into_view_if_needed()
    page.screenshot(path=str(out/'rm-simple-effects.png'))
    rm.evaluate('''() => { const u=__jeTestUi;u.descriptivePlotHorizontalAxis.setValue('Time');u.descriptivePlotSeparateLines.setValue('Group');
        u.barPlotHorizontalAxis.setValue('Time');u.rainCloudHorizontalAxis.setValue('Time');u.qqPlot.setValue(true);u.residualPlot.setValue(true); }''')
    wait_for(lambda:result.locator('[style*="background-image"]').count()>=5,page,seconds=20)
    def plots_ready():
        sizes=result.locator('[style*="background-image"]').evaluate_all('''async elements => Promise.all(elements.map(async el => {
            const url=el.style.backgroundImage.slice(5,-2);const response=await fetch(url);
            return response.ok && response.headers.get('content-type')==='image/png' ? (await response.blob()).size : 0;
        }))''')
        return sizes if len(sizes)>=5 and all(size>1000 for size in sizes) else False
    sizes=wait_for(plots_ready,page,seconds=30)
    result.get_by_text('Descriptive Plot',exact=True).scroll_into_view_if_needed()
    page.screenshot(path=str(out/'rm-plots.png'))
    # Check the standard ANOVA entrypoint too, including a full native table.
    regular=open_analysis('ANOVA')
    tag_controls(regular)
    anova_width=assignment_width(regular,'dependent')
    regular.evaluate('''() => { const u=__jeTestUi;u.dependent.setValue('Outcome');u.fixedFactors.setValue(['Group','Context']);u.covariates.setValue(['Age']);
        u.simpleMainEffectFactor.setValue('Group');u.simpleMainEffectModeratorFactorOne.setValue('Context');u.simpleEffectSizeEstimates.setValue(true);u.effectSizeEstimates.setValue(true); }''')
    result=wait_for(lambda:results_with('Context = A'),page)
    assert 'Context = B' in result.locator('body').inner_text()
    regular.locator('[data-je-control="dependent"]').scroll_into_view_if_needed()
    page.screenshot(path=str(out/'anova-wider-inputs.png'))
    regular.get_by_text('Simple Main Effects',exact=True).click()
    page.screenshot(path=str(out/'anova-simple-effects.png'))
    regular.evaluate('''() => {const u=__jeTestUi;u.residualsSavedToDataColumn.setValue('ANOVA residuals');
        u.predictionsSavedToDataColumn.setValue('ANOVA predictions');
        u.residsOV.setValue({value:true,vars:[]});u.predictOV.setValue({value:true,vars:[]});}''')
    wait_for(lambda:results_with('were added to the dataset'),page)
    outputs=wait_for(lambda:regular.evaluate('''() => {const a=__jeTestUi.residsOV.value(),b=__jeTestUi.predictOV.value();
        return a?.vars?.length && b?.vars?.length ? {residuals:a,predictions:b}:null;}'''),page)
    def output_names(frame=regular,prefix='ANOVA'):
        names=frame.evaluate('''async()=>{const source=Object.values(__jeTestUi).find(c=>c.resources?.columns);
            const data=await source.dataSupport.requestData('columns',null);
            return data.columns.filter(c=>c.columnType==='output').map(c=>c.name);}''')
        return names if f'{prefix} residuals' in names and f'{prefix} predictions' in names else False
    outputs['column_names']=wait_for(output_names,page)
    ancova=open_analysis('ANCOVA');tag_controls(ancova)
    ancova_width=assignment_width(ancova,'dependent')
    for variable,target in [('Outcome','dependent'),('Group','fixedFactors'),('Context','fixedFactors'),('Age','covariates')]:
        source=ancova.get_by_text(variable,exact=True).filter(visible=True)
        source.click();source.drag_to(ancova.locator(f'[data-je-control="{target}"]'))
        wait_for(lambda:ancova.evaluate('''([name,value])=>{const x=__jeTestUi[name].value();return Array.isArray(x)?x.includes(value):x===value;}''',[target,variable]),page)
    result=wait_for(lambda:results_with('complete subjects','JASP Enhanced ANCOVA'),page,seconds=30)
    ancova.locator('[data-je-control="dependent"]').scroll_into_view_if_needed()
    page.screenshot(path=str(out/'ancova-wider-inputs.png'))
    ancova.get_by_text('Assumption Checks',exact=True).click()
    ancova.get_by_text('Homogeneity of regression slopes',exact=True).click()
    result=wait_for(lambda:results_with('All factor × covariate interactions','JASP Enhanced ANCOVA'),page)
    ancova.evaluate('''()=>{const u=__jeTestUi;u.simpleMainEffectFactor.setValue('Group');u.simpleMainEffectModeratorFactorOne.setValue('Context');
        u.simpleEffectsPostHoc.setValue(true);u.marginalMeanTerms.setValue([['Group']]);
        u.descriptivePlotHorizontalAxis.setValue('Age');u.descriptivePlotSeparateLines.setValue('Group');u.qqPlot.setValue(true);u.residualPlot.setValue(true);
        u.barPlotHorizontalAxis.setValue('Group');u.rainCloudHorizontalAxis.setValue('Group');u.showSyntax.setValue(true);}''')
    result=wait_for(lambda:results_with('Context = B','JASP Enhanced ANCOVA'),page)
    assert 'Context = A' in result.locator('body').inner_text()
    assert 'Covariate checks:' not in result.locator('body').inner_text()
    sizes=wait_for(plots_ready,page,seconds=30)
    result.get_by_text('Descriptive Plot',exact=True).scroll_into_view_if_needed()
    page.screenshot(path=str(out/'ancova-covariate-plot.png'))
    ancova.get_by_text('Simple Main Effects',exact=True).click()
    result.get_by_text('Simple Main Effects',exact=True).scroll_into_view_if_needed()
    page.screenshot(path=str(out/'ancova-simple-effects.png'))
    ancova.evaluate('''()=>{const u=__jeTestUi;u.residualsSavedToDataColumn.setValue('ANCOVA residuals');u.predictionsSavedToDataColumn.setValue('ANCOVA predictions');
        u.residsOV.setValue({value:true,vars:[]});u.predictOV.setValue({value:true,vars:[]});}''')
    ancova_outputs=wait_for(lambda:output_names(ancova,'ANCOVA'),page,seconds=30)
    assert not errors,errors
    report=dict(gui_errors=errors,rm_initial_grid=True,keyboard_factor_editing=True,measurement_drag_and_drop=True,
        virtual_factor_simple_effects=True,two_moderator_levels=True,pooling_toggle=True,plots=5,anova_entrypoint=True,
        native_dataset_outputs=outputs)
    report['assignment_dimensions']={'anova':anova_width,'repeated_measures':rm_width}
    report['ancova']={'assignment_dimensions':ancova_width,'drag_and_drop':True,'slopes':True,'simple_effects':True,'plots':len(sizes),'outputs':ancova_outputs}
    (out/'gui-checks.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('GUI acceptance checks passed:',', '.join(key for key,value in report.items() if value is True))
