"""Inspect the deliverable and smoke-test its extracted R package."""
from pathlib import Path
import zipfile, json, hashlib, subprocess, os, uuid

root=Path(__file__).resolve().parent.parent
artifact=root/'jaspEnhancedAnova_0.3.0.jmo'
destination=root/'build'/('artifact-check-'+uuid.uuid4().hex[:8])
destination.mkdir(parents=True)
with zipfile.ZipFile(artifact) as archive:
    for entry in archive.infolist():
        if not (destination/entry.filename).resolve().is_relative_to(destination.resolve()):
            raise RuntimeError('Unsafe archive path: '+entry.filename)
    for name in ['enhancedAnova','enhancedRepeatedMeasuresAnova','enhancedAncova']:
        code=archive.read('jaspEnhancedAnova/ui/'+name+'.js').decode('utf8')
        assert '__jeTestUi' not in code,'Test hooks must never ship'
        assert 'minWidth: 300' in code,'Wider assignment controls missing'
        assert 'execute: function(ui) { }' not in code,'Unbound GUI event'
        assert 'minmax(320px, 1fr)' in code,'Assignment layout missing'
    archive.extractall(destination)
home=Path(os.environ.get('JAMOVI_HOME','C:/Program Files/jamovi 2.7.41.0'))
subprocess.run([str(home/'Frameworks/R/bin/Rscript.exe'),str(root/'scripts/check-package.R'),
    str(destination/'jaspEnhancedAnova/R')],cwd=root,check=True)
report=dict(artifact=artifact.name,bytes=artifact.stat().st_size,
    sha256=hashlib.file_digest(artifact.open('rb'),'sha256').hexdigest(),
    production_ui=True,packaged_entrypoints=True,extracted_library=str(destination/'jaspEnhancedAnova/R'))
(root/'build/acceptance/bundle-check.json').write_text(json.dumps(report,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in report.items() if k!='extracted_library'},indent=2))
