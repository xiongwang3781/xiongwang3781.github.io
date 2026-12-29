// Run the Python package on this device. Only runtime files are fetched.
const cdn = 'https://cdn.jsdelivr.net/pyodide/v0.28.3/full/';
const pypi = 'https://files.pythonhosted.org/packages/09/fc/c347fe710a3bc70aa7fae818b588781d79de887c859297db44edc69fdad1/mtex-1.0.0-py3-none-any.whl';
const digest = '25acfeb9a2de2460d76bc2a84705a51fd4fed070d3340cf50fbebdd38f370d59';
async function boot() {
  // A portable Pages deployment can carry its own Python and wheel files.
  const local = new URL('./runtime/',self.location.href).href;
  const bundled = await fetch(local+'pyodide-lock.json',{method:'HEAD'})
    .then(r=>r.ok && !r.headers.get('content-type')?.includes('text/html'))
    .catch(()=>false);
  const runtime = bundled ? local : cdn;
  const wheel = bundled ? runtime+'mtex-1.0.0-py3-none-any.whl' : pypi;
  importScripts(runtime+'pyodide.js');
  const py=await loadPyodide({indexURL:runtime});
  const [archive,script]=await Promise.all([
    fetch(wheel).then(r=>r.arrayBuffer()),
    fetch('./ebsd.py').then(r=>r.text()),
    py.loadPackage(['numpy','scipy'])
  ]);
  const sha = new Uint8Array(await crypto.subtle.digest('SHA-256',archive));
  if (Array.from(sha,v=>v.toString(16).padStart(2,'0')).join('')!==digest) throw Error('Wheel checksum');
  py.unpackArchive(new Uint8Array(archive),'zip',{extractDir:'/home/pyodide'});
  await py.runPythonAsync(script);
  return py;
}
let ready;
self.onmessage=async event=>{
  const {content,threshold,minPixels}=event.data;
  try {
    const py=await (ready??=boot());
    self.postMessage({status:'processing'});
    const analyze=py.globals.get('analyze');
    try {
      const data=JSON.parse(analyze(content,threshold,minPixels));
      self.postMessage({data});
    } finally {analyze.destroy();}
  } catch (e) {
    self.postMessage({error:e.message.split('\n').filter(Boolean).at(-1).slice(0,180)});
  }
};
