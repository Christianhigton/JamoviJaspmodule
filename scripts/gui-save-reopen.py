"""Save and reopen the workspace-owned ANCOVA acceptance session."""
from pathlib import Path
import sys,time,subprocess,json,uuid
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'build/python'));sys.stdout.reconfigure(encoding='utf8')
from playwright.sync_api import sync_playwright,Error
saved=Path(sys.argv[sys.argv.index('--resume')+1]).resolve() if '--resume' in sys.argv else root/'build/acceptance'/('ancova-session-'+uuid.uuid4().hex[:8]+'.omv')
assert saved.resolve().is_relative_to(root.resolve())

def wait_for(fn,seconds=35):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        try:value=fn()
        except Error:value=None # jamovi replaces its temporary startup page
        if value:return value
        time.sleep(.15)
    raise AssertionError('Timed out waiting for saved ANCOVA acceptance state.')

if '--resume' not in sys.argv:
    with sync_playwright() as p:
        browser=p.chromium.connect_over_cdp('http://127.0.0.1:9222')
        page=next(page for page in browser.contexts[0].pages if 'gui-data' in page.title())
        # Save through the native browser model with an explicit workspace path.
        controls=page.locator('jmv-browser').filter(visible=True)
        if not controls.count():page.keyboard.press('Control+Shift+s')
        controls.first.wait_for()
        controls.first.evaluate('''(el,path)=>{if(el.model.clickProcess!=='save')throw Error('Not a Save As control');el.model.requestSave({path});}''',str(saved))
        wait_for(lambda:saved.exists() and saved.stat().st_size>1000)
        wait_for(lambda:saved.stem in page.title())
    subprocess.run([sys.executable,str(root/'scripts/gui-launch.py'),'--stop'],cwd=root,check=True)
    subprocess.run([sys.executable,str(root/'scripts/gui-launch.py'),'--installed','--file',str(saved)],cwd=root,check=True)

with sync_playwright() as p:
    def connect():
        try:return p.chromium.connect_over_cdp('http://127.0.0.1:9222')
        except Exception:return None
    browser=wait_for(connect)
    def find_page():
        return next((page for page in browser.contexts[0].pages if not page.is_closed() and saved.stem in page.title()),None)
    page=wait_for(find_page);page.set_default_timeout(10000)
    def result_frame():
        return next((f for f in page.frames if not f.evaluate('!!window.__jeTestUi') and f.locator('body').inner_text().startswith('JASP Enhanced ANCOVA')),None)
    result=wait_for(result_frame)
    container=page.locator('[data-analysis-name="enhancedAncova"]').first
    cover=container.locator('.jmv-results-cover')
    if cover.is_visible():cover.click(position={'x':20,'y':20})
    else:container.click(position={'x':20,'y':20})
    def option_frame():
        return next((f for f in page.frames if f.evaluate('!!window.__jeTestUi?.modelTermsStructured') and f.frame_element().is_visible()),None)
    options=wait_for(option_frame)
    state=options.evaluate('''()=>Object.fromEntries(['dependent','fixedFactors','covariates','simpleMainEffectFactor','simpleMainEffectModeratorFactorOne','descriptivePlotHorizontalAxis','slopeHomogeneity'].map(n=>[n,__jeTestUi[n].value()]))''')
    assert state['dependent']=='Outcome',state
    assert state['covariates']==['Age'],state
    assert state['simpleMainEffectFactor']=='Group' and state['simpleMainEffectModeratorFactorOne']=='Context',state
    assert state['slopeHomogeneity'] and state['descriptivePlotHorizontalAxis']=='Age',state
    options.evaluate('__jeTestUi.homogeneityTests.setValue(true)')
    wait_for(lambda:'Levene' in result.locator('body').inner_text())
    assert 'Context = B' in result.locator('body').inner_text()
    page.screenshot(path=str(root/'build/acceptance/ancova-reopened.png'))
    (root/'build/acceptance/save-reopen.json').write_text(json.dumps(dict(file=str(saved),options=state,recomputed=True),indent=2),encoding='utf8')
    print('ANCOVA save/reopen, option persistence, and recomputation passed.')
