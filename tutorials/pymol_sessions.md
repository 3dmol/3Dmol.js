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

The three molecular loaders leave the viewer camera under the application's
control. Call `viewer.zoomTo()` and `viewer.render()` to display their result.
They accept an `ArrayBuffer`, a `Uint8Array`, or base64. Remote structure URLs
and the UI's **Load structure** form read PSE as binary molecular data.
For example, a notebook can use the molecular loader with a base64 string.
Use a 3Dmol.js build that includes PSE support. The `js` argument to
`py3Dmol.view` can select the URL of that build.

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
  colors and supported representation settings into native 3Dmol styles.
- **Scene.** Rotation, pan, center, projection, field of view, clipping planes,
  and solid background. Visible atom labels use their stored text. Distances use
  saved endpoints. 3Dmol calculates solid and wireframe molecular surfaces from
  the imported coordinates, so mesh detail can differ from PyMOL.

The reader supports portable list records and little-endian packed atom and
bond layout 181, including gzip and PyMOL's legacy compressed session envelope.
It reads pickle data in the browser without running embedded Python. Unsupported
pickle instructions and packed layouts produce errors. To convert an older
packed layout, open it in PyMOL, run `set pse_binary_dump, 0`, then save a new
PSE file.

### Recommended improvements to the core library

| Current limitation | Recommended core change |
| --- | --- |
| Surfaces, distance endpoints, and label positions belong to the imported state. They require additional work to follow an animated molecule. | Let annotations and surfaces reference model and atom IDs, and update or invalidate them on frame changes. |
| Multiple simultaneous PyMOL states, per-object state overrides, and movie timelines do not fit a single shared frame counter. | Give scene objects explicit state tracks and a mapping from scene frames to object states. |
| A PyMOL ribbon is approximated as a trace. Dot surfaces, ellipsoids, and some cartoon modes have no corresponding atom style. | Extend atom representations with dot surfaces, anisotropic ellipsoids, and selectable ribbon geometry. |
| Per-bond color and radius overrides exist on atoms, indexed by position in each atom's neighbor list. Reindexing atoms and bonds on import complicates preserving and editing those overrides. | Expose bond selection and styling by stable endpoint IDs on top of the existing bond renderer. |
| The molecular loaders flatten group membership and omit named selections and saved scene presets. | Add named object groups and reusable selections to the core scene state, with visibility and camera presets that can be serialized. |

Maps, CGO objects, and angle/dihedral annotations are outside this importer.
Future parser work could translate supported subsets into the existing volume,
shape, and label APIs.
