"""Build with jamovi's R and only workspace-owned dependency libraries."""
from pathlib import Path
import os, shutil, subprocess, sys

root = Path(__file__).resolve().parent.parent
home = Path(os.environ.get('JAMOVI_HOME', 'C:/Program Files/jamovi 2.7.41.0'))
node = Path(os.environ.get('JAMOVI_NODE', 'C:/Users/fhigton/AppData/Local/R/win-library/4.3/node/node.exe'))
compiler = Path(os.environ.get('JAMOVI_COMPILER', 'C:/Users/fhigton/AppData/Local/R/win-library/4.3/jmvtools/node_modules/jamovi-compiler/index.js'))
source = root/'jaspEnhancedAnova'
if '--test-install' in sys.argv:
    subprocess.run([sys.executable,str(root/'scripts/gui-launch.py'),'--stop'],check=True)
deps = root/'build/rlib'
library = source/'build/R4.5.0-x64-win64'
library.mkdir(parents=True,exist_ok=True)
for package in deps.iterdir():
    if package.is_dir() and not package.name.startswith('00LOCK'):
        shutil.copytree(package,library/package.name,dirs_exist_ok=True)
env = os.environ.copy()
env['LC_ALL'] = 'English_United Kingdom.utf8'
env['LANG'] = 'English_United Kingdom.utf8'
mode=['--build',str(source),'--jmo',str(root/'jaspEnhancedAnova_0.3.0.jmo')]
if '--test-install' in sys.argv:
    destination=root/'build/gui-profile/AppData/Roaming/jamovi/modules'
    destination.mkdir(parents=True,exist_ok=True)
    mode=['--install',str(source),'--to',str(destination)]
subprocess.run([str(node),str(compiler),*mode,'--home',str(home),
    '--assume-app-version','2.7.41','--skip-deps'],
    cwd=root,env=env,check=True)
for name in ['enhancedAnova','enhancedRepeatedMeasuresAnova','enhancedAncova']:
    compiled=(source/'build/js'/f'{name}.src.js').read_text(encoding='utf8')
    if 'execute: function(ui) { }' in compiled:
        raise RuntimeError(f'{name}: a GUI event compiled to an empty handler')
