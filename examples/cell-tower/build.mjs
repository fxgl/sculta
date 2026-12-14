// Rebuild the editable parts while retaining the Houdini surfaces: node build.mjs > tower.glb
import { readFile } from 'node:fs/promises';
import { loadSculta } from '../../lib/index.mjs';

const session = (await loadSculta()).createSession();
try {
  session.insertAsset('CellTower.glb', await readFile(new URL('CellTower.glb', import.meta.url)));
  const script = await readFile(new URL('CellTower.sculta', import.meta.url), 'utf8');
  const result = session.eval(`load_scene("CellTower.glb", yup=true)\n${script}`, { strict: true });
  if (!result.ok) throw new Error(result.text);
  process.stdout.write(session.exportSceneBytes('glb'));
} finally {
  session.free();
}
