Use `addPymolSession` to open the visible scene at the state saved in a PyMOL
session. It appends one model per visible molecular object, applies the saved
camera and background to the viewer, and renders when the surfaces are ready.

```javascript
const bytes = await $3Dmol.getbin("example.pse");
const imported = await viewer.addPymolSession(bytes);
console.log(imported.models, imported.unsupported);
```

For a local file chosen in a browser, pass `await file.arrayBuffer()` instead.
The result includes the newly added models, labels, shapes, and surface IDs.
`unsupported` lists recognized representations and object types that were
skipped. It does not enumerate every PyMOL setting or rendering difference.

### Choosing what to load

| API | Result |
| --- | --- |
| `await viewer.addPymolSession(bytes)` | Visible objects as separate models at the saved state, plus the saved view, atom labels, distance annotations, and molecular surfaces |
| `viewer.addModel(bytes, "pse")` | One model combining visible molecular objects at the saved state, with bonds and atom styles |
| `viewer.addModels(bytes, "pse")` | One independently styleable model per visible molecular object at the saved state |
| `viewer.addModelsAsFrames(bytes, "pse")` | One combined model with a frame for each state, starting at frame zero. Static singletons follow the session's display setting |

Only `addPymolSession` applies the saved global `transparency_mode` to the
whole viewer, including existing models.

The three molecular loaders accept an `ArrayBuffer`, a `Uint8Array`, or base64. Remote structure URLs
and the UI's **Load structure** form read PSE as binary molecular data.
For example, a notebook can use the molecular loader with a base64 string.

```python
import base64
from pathlib import Path
import py3Dmol

data = base64.b64encode(Path("example.pse").read_bytes()).decode("ascii")
view = py3Dmol.view()
view.addModel(data, "pse")
view.zoomTo()
view.show()
```

### What the import preserves

- **Structure.** Coordinates, explicit bonds and bond orders, atom and residue
  names, chain and insertion codes, secondary structure, and object names
  (`atom.properties.pymolObject`). Disabled objects and members of disabled
  groups are skipped.
- **Appearance.** Lines, sticks, spheres, nonbonded crosses and spheres,
  cartoons, and ribbons drawn as backbone traces. The importer resolves atom
  colors and supported representation settings into native 3Dmol.js styles.
  Aromatic sticks use `aromaticStyle: "inset"`: a full-radius bond centered on
  the atoms with thinner dashes inside the ring. Disabling PyMOL's `valence`
  display at the session, object, or state level imports `singleBonds: true`.
  3Dmol.js calculates solid and wireframe molecular surfaces from
  the imported coordinates, so mesh detail can differ from PyMOL.
- **Scene.** Rotation, pan, center, projection, field of view, clipping planes,
  and solid background. Visible atom labels use their stored text. Distances use
  saved endpoints. 


