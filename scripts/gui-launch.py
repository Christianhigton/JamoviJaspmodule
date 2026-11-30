"""Launch an isolated jamovi profile for GUI acceptance checks."""
from pathlib import Path
import os, subprocess, zipfile, sys

root=Path(__file__).resolve().parent.parent
home=Path(os.environ.get('JAMOVI_HOME','C:/Program Files/jamovi 2.7.41.0'))
profile=root/'build/gui-profile'
if '--stop' in sys.argv:
    record=root/'build/gui-process.txt'
    if not record.exists():
        print('No isolated test process recorded.');sys.exit(0)
    pid=int(record.read_text())
    query=f'(Get-CimInstance Win32_Process -Filter "ProcessId = {pid}").CommandLine'
    result=subprocess.run(['powershell.exe','-NoProfile','-NonInteractive','-Command',query],capture_output=True,text=True,check=True)
    command=result.stdout.strip()
    if not command:
        print('Isolated test process already stopped.');sys.exit(0)
    if str(profile).lower() not in command.lower() or 'jamovi.exe' not in command.lower():
        raise RuntimeError('Refusing to stop a process that does not match the isolated test profile.')
    subprocess.run(['taskkill','/PID',str(pid),'/T','/F'],capture_output=True,check=True)
    print('Stopped isolated jamovi test process.');sys.exit(0)
env=os.environ.copy()
env.pop('ELECTRON_RUN_AS_NODE',None)
for key,path in [('APPDATA',profile/'AppData/Roaming'),('LOCALAPPDATA',profile/'AppData/Local'),('USERPROFILE',profile),('HOME',profile)]:
    path.mkdir(parents=True,exist_ok=True);env[key]=str(path)
env['PATH']=str(home/'bin')+os.pathsep+env['PATH']
code='from jamovi.core import Dirs; print(Dirs.app_data_dir())'
result=subprocess.run([str(home/'Frameworks/python/python.exe'),'-c',code],env=env,cwd=home/'bin',capture_output=True,text=True)
if result.returncode:
    raise RuntimeError(result.stderr)
appdata=Path(result.stdout.strip())
if not appdata.resolve().is_relative_to(profile.resolve()):
    raise RuntimeError('Test profile did not resolve inside the workspace: '+str(appdata))
modules=appdata/'modules';modules.mkdir(parents=True,exist_ok=True)
if '--installed' not in sys.argv:
    with zipfile.ZipFile(root/'jaspEnhancedAnova_0.3.0.jmo') as archive:
        archive.extractall(modules)
log=(root/'build/gui-launch.log').open('w',encoding='utf8')
args=[str(home/'bin/jamovi.exe'),'--remote-debugging-port=9222',
    '--user-data-dir='+str(profile/'Chromium'),'--temp']
if '--data' in sys.argv:
    data=root/'build/gui-data.csv'
    if not data.exists():
        subprocess.run([str(home/'Frameworks/R/bin/Rscript.exe'),str(root/'scripts/gui-data.R')],cwd=root,check=True)
    args.append(str(data))
if '--file' in sys.argv:
    saved=Path(sys.argv[sys.argv.index('--file')+1]).resolve()
    if not saved.is_relative_to(root.resolve()) or not saved.is_file():
        raise RuntimeError('The saved test file must exist inside the workspace.')
    args.append(str(saved))
process=subprocess.Popen(args,env=env,cwd=home/'bin',stdout=log,stderr=log,
    creationflags=subprocess.CREATE_NO_WINDOW)
(root/'build/gui-process.txt').write_text(str(process.pid))
print('Launched isolated jamovi test profile. PID:',process.pid)
