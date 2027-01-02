// A model is a collection of related atoms.  Bonds are only allowed between
//atoms in the same model. An atom in a frame is located by its model id and
//atom-array index; input-file serial numbers need not be unique.
//A glmodel knows how to apply the styles on each atom to create a gl object
import { Geometry, Material, StickImposterMaterial } from "./WebGL";
import { disposeObjectResources } from "./WebGL/disposeObjectResources";
import { Sphere, Cylinder } from "./WebGL/shapes";
import { Vector3, Matrix4, conversionMatrix3, Matrix3, XYZ } from "./WebGL/math";
import { Color, CC, ColorschemeSpec, ColorSpec } from "./colors";
import { InstancedMaterial, SphereImposterMaterial, RingImposterMaterial, MeshLambertMaterial, Object3D, Mesh, LineBasicMaterial, Line, LineStyle } from "./WebGL";
import { CAP, GLDraw } from "./GLDraw"
import { CartoonStyleSpec, drawCartoon } from "./glcartoon";
import { elementColors } from "./colors";
import { get, deepCopy, extend, getExtent, getAtomProperty, makeFunction, getPropertyRange, specStringToObject, getbin, getColorFromStyle, inflateString } from "./utilities";
import { Gradient, GradientType } from "./Gradient";
import { Parsers } from "./parsers";
import { isPSEFormat } from "./parsers/formats";
import { NetCDFReader } from "netcdfjs"
import { AtomSelectionSpec, AtomSpec } from "./specs";
import { GLViewer } from "GLViewer";
import { ArrowSpec } from "GLShape";
import { ParserOptionsSpec } from "./parsers/ParserOptionsSpec";
import { LabelSpec } from "Label";
import { assignBonds } from "./parsers/utils/assignBonds";

/**
 * GLModel represents a group of related atoms, their bonds, styles, and optional
 * trajectory frames. Obtain models from GLViewer.addModel or GLViewer.getModel.
 * Bonds connect atoms within one model. Style and atom changes take effect on the
 * next viewer.render(); model mutators generally do not return the model for chaining.
 * @class
 */
export class GLModel {

    // class variables go here
    static defaultAtomStyle: AtomStyleSpec = {
        line: {}
    };

    static defaultlineWidth = 1.0;

    // Reference: A. Bondi, J. Phys. Chem., 1964, 68, 441.
    // https://en.wikipedia.org/wiki/Van_der_Waals_radius
    static vdwRadii = {
        "H": 1.2,
        "He": 1.4,
        "Li": 1.82,
        "Be": 1.53,
        "B": 1.92,
        "C": 1.7,
        "N": 1.55,
        "O": 1.52,
        "F": 1.47,
        "Ne": 1.54,
        "Na": 2.27,
        "Mg": 1.73,
        "Al": 1.84,
        "Si": 2.1,
        "P": 1.8,
        "S": 1.8,
        "Cl": 1.75,
        "Ar": 1.88,
        "K": 2.75,
        "Ca": 2.31,
        "Ni": 1.63,
        "Cu": 1.4,
        "Zn": 1.39,
        "Ga": 1.87,
        "Ge": 2.11,
        "As": 1.85,
        "Se": 1.9,
        "Br": 1.85,
        "Kr": 2.02,
        "Rb": 3.03,
        "Sr": 2.49,
        "Pd": 1.63,
        "Ag": 1.72,
        "Cd": 1.58,
        "In": 1.93,
        "Sn": 2.17,
        "Sb": 2.06,
        "Te": 2.06,
        "I": 1.98,
        "Xe": 2.16,
        "Cs": 3.43,
        "Ba": 2.68,
        "Pt": 1.75,
        "Au": 1.66,
        "Hg": 1.55,
        "Tl": 1.96,
        "Pb": 2.02,
        "Bi": 2.07,
        "Po": 1.97,
        "At": 2.02,
        "Rn": 2.20,
        "Fr": 3.48,
        "Ra": 2.83,
        "U": 1.86
    };

    // class functions
    // return true if a and b represent the same style
    static sameObj(a, b) {
        if (a && b)
            return JSON.stringify(a) == JSON.stringify(b);
        else
            return a == b;
    };

    public unitCellObjects: any;

    // private variables
    private atoms: AtomSpec[] = [];
    private frames: any = [];
    private frameRequest = 0;
    private box: number[] | null = null;
    private atomdfs: any = null; //depth first search over connected components
    private id = 0;
    private hidden: any = false;
    private molObj: any = null;
    private renderedMolObj: any = null;
    private lastColors: any = null;
    private modelData: any = {};
    private modelDatas: any = null; //if there is different modelData per frame
    private idMatrix = new Matrix4();
    private dontDuplicateAtoms = true;
    private defaultColor = elementColors.defaultColor;

    private options: any;
    private ElementColors: any;

    private viewer: GLViewer;

    private readonly defaultSphereRadius: number;
    private readonly defaultCartoonQuality: number;
    // bonds as cylinders
    private readonly defaultStickRadius = 0.25;
    private _drawnAromaticRings: Set<string> = new Set();
    private _ringCache: Map<string, number[] | null> = new Map();
    // Per-atom sphere opacity (issue #166), imposter path: translucent atoms are routed into
    // this SEPARATE geometry during createMolObj's scan, so opaque atoms keep the opaque pass.
    // One mesh holding both breaks under the renderer's transparentDepth prime: the ghost
    // surfaces' depth suppresses the opaque atoms BEHIND them in the same mesh, so ghosts
    // blend against the background and read as dark, not translucent.
    //
    // Non-null ONLY while createMolObj runs on the imposter path AND the sphere-styled atoms
    // disagree about opacity. A model where they all agree is indistinguishable from the
    // pre-existing whole-model style, so it keeps the legacy material path and this stays
    // null -- which is what makes the reroute below unreachable for that case.
    private _transSphereGeo: Geometry | null = null;

    // ── Coordinate-only animation fast path ───────────────────────────────────────────────
    // The normal trajectory path (setFrame) nulls molObj, so every frame regenerates the whole
    // molecule and reallocates every GPU buffer. But when only coordinates change, colors,
    // radii, alphas and face indices all stay valid -- the sole thing that moves is position.
    //
    // Every position this model writes is a point on the segment between two atoms:
    //     p = a1 + (a2 - a1) * t
    // Spheres are the degenerate case (a1 === a2, t = 0). A whole-bond stick imposter stores
    // a1 at t=0 in the vertex array and a2 at t=1 in the NORMAL array (that's how the imposter
    // encodes its two endpoints). A color-split half-bond is t = 0 -> 0.5 and 0.5 -> 1. Lines
    // are the same, one vertex at a time. So one recipe covers all three representations, and
    // replaying it is exact rather than an approximation.
    //
    // WHICH array a span writes to matters: ARR_VERTEX moves geometry, ARR_NORMAL moves a stick
    // imposter's far endpoint. Both are position data despite the name.
    //
    // Atoms are recorded by INDEX into the atom list the geometry was built from, not by object
    // reference, and resolved against this.atoms when replaying. That is what keeps the replay
    // correct after setFrame(): it installs a different atom list (new objects) per frame, and
    // a trajectory guarantees the same atoms in the same order, which is all an index needs.
    private _coordMap: Array<{
        geometry: Geometry; geoGroup: any; arr: number; start: number; count: number;
        a1: number; a2: number; t: number;
    }> | null = null;
    private _coordIndex: Map<AtomSpec, number> | null = null;   // atom object -> index, during a build
    private _coordAtomCount = 0;                                  // length of the list that was built
    // False when a representation cannot be expressed by fixed points on bond axes.
    // This includes unsupported meshes, offset bonds and length-dependent dash layouts.
    // syncAtomPositions() refuses to run when this is false rather than leaving stale geometry.
    private _coordMapComplete = true;
    // Picking-shape counterpart of _coordMap: every intersection shape point written during
    // createMolObj (sphere center, cylinder c1/c2, line endpoint) is a1 + (a2 - a1) * t against
    // this.atoms. Replayed in syncAtomPositions() so clickable/hoverable models keep the fast path.
    private _pickMap: Array<{
        shape: Sphere | Cylinder | Vector3; which: number;
        a1: number; a2: number; t: number;
    }> | null = null;
    private _pickMapComplete = true;
    // Built per-atom intersectionShape objects indexed by atom index, so multi-frame
    // setFrame(n, {fast: true}) can attach updated shapes to the new frame's atoms and refuse
    // when an atom gained clickable/hoverable after the last build.
    private _pickShapes: Array<any | null> | null = null;
    // Set by drawBondSticks around each drawCyl call so the (static) imposter writer can see
    // which two atoms the cylinder it is about to emit belongs to, and, when the bond touches a
    // translucent stick atom, the stick twin and the two atoms' opacities (see _transStickGeo).
    private static _bondCtx: {
        model: any; geometry: Geometry; a1: AtomSpec; a2: AtomSpec;
        twin: Geometry | null; alpha1: number; alpha2: number;
    } | null = null;

    // Sphere imposters only. A sphere imposter's RADIUS is not a uniform or a separate buffer --
    // it is the billboard quad's own extent, written into the normal array as the four corner
    // offsets (-r,+r) (-r,-r) (+r,-r) (+r,+r). So animating size means rewriting those corners,
    // which is a normal-array update and rides the same fast path stick endpoints do.
    private _sphereRadiusMap: Array<{
        geometry: Geometry; geoGroup: any; startv: number; radius: number; atom: number;
    }> | null = null;

    // Translucent sphere imposters only (the per-atom opacity twin, issue #166). Their opacity
    // is the twin's stride-1 alphaArray, four entries per atom (one per billboard corner), so
    // changing it in place means rewriting those four values and re-uploading that one buffer.
    // Atoms built opaque live in the opaque mesh, which has no alpha channel, and are not here.
    // The renderer's back-to-front sort (sortAlphaQuads) permutes only the face array, never
    // the vertex data, so a recorded startv stays valid across frames.
    private _sphereAlphaMap: Array<{
        geometry: Geometry; geoGroup: any; startv: number; atom: number;
    }> | null = null;
    // Set by setOpacityAnimated(): build the translucent twin even when every translucent sphere
    // shares one opacity, so syncAtomOpacities() has per-vertex alpha to rewrite. Off by
    // default, which keeps uniform-opacity models on the legacy whole-material path.
    private _opacityAnimated = false;

    // Per-atom stick opacity, imposter path: the stick twin, the sticks' counterpart of
    // _transSphereGeo. Bonds touching a translucent stick atom are split at the midpoint, and
    // each half whose atom is translucent is routed into this SEPARATE geometry, carrying that
    // atom's opacity on its four vertices; the atom's joint cap goes to the twin's own
    // sphereGeometry. Halves belonging to opaque atoms stay in the opaque stick mesh, exactly as
    // opaque spheres stay out of the sphere twin.
    //
    // Non-null ONLY while createMolObj runs on the imposter path AND the stick-styled atoms
    // disagree about opacity, or setOpacityAnimated() opted in. Left null, the routing cannot
    // fire and sticks render exactly as they always have.
    private _transStickGeo: Geometry | null = null;
    // The stick twin's half-sticks and joint caps, four vertices each, with the atom whose
    // opacity and color they carry, so syncAtomOpacities() and syncAtomColors() rewrite sticks
    // alongside spheres. `stick` marks a stick imposter, whose blue channel is sign-coded per
    // vertex (see drawStickImposter); a joint cap is a sphere imposter. The renderer's
    // back-to-front sort permutes only faces, so startv stays valid, as for _sphereAlphaMap.
    private _stickAlphaMap: Array<{
        geometry: Geometry; geoGroup: any; startv: number; atom: number; stick: boolean;
    }> | null = null;

    constructor(mid, options?, viewer?) {

        this.options = options || {};
        this.viewer = viewer;
        this.ElementColors = (this.options.defaultcolors) ? this.options.defaultcolors : elementColors.defaultColors;

        this.defaultSphereRadius = (this.options.defaultSphereRadius) ? this.options.defaultSphereRadius : 1.5;
        this.defaultCartoonQuality = (this.options.cartoonQuality) ? this.options.cartoonQuality : 10;
        this.id = mid;
    }
    // return proper radius for atom given style
    /**
     *
     * @param {AtomSpec} atom
     * @param {atomstyle} style
     * @return {number}
     *
     */
    private getRadiusFromStyle(atom: AtomSpec, style: SphereStyleSpec | ClickSphereStyleSpec | CrossStyleSpec) {
        var r = this.defaultSphereRadius;
        if (typeof (style.radius) != "undefined")
            r = style.radius;
        else if (GLModel.vdwRadii[atom.elem])
            r = GLModel.vdwRadii[atom.elem];
        else if (atom.elem.length > 1) { //see if adjusting case helps
            let e: string = atom.elem;
            e = e[0].toUpperCase() + e[1].toLowerCase();
            if (GLModel.vdwRadii[e])
                r = GLModel.vdwRadii[e];
        }

        if (typeof (style.scale) != "undefined")
            r *= style.scale;
        return r;
    };

    /**
     * Visual radius in model units of an atom under its current styles: the largest positive
     * finite radius among its visible sphere, stick, and cross styles. Atoms with only line,
     * cartoon, hidden, click-only, non-finite, negative, or no styles report 0. Has no side
     * effects.
     *
     * @param {AtomSpec} atom
     * @return {number}
     */
    public getAtomRadius(atom: AtomSpec): number {
        if (!atom || !atom.style) return 0;
        const style: AtomStyleSpec = atom.style;
        let radius = 0;
        const include = (candidate: number) => {
            if (Number.isFinite(candidate) && candidate > radius)
                radius = candidate;
        };
        if (style.sphere && !style.sphere.hidden) {
            include(this.getRadiusFromStyle(atom, style.sphere));
        }
        if (style.stick && !style.stick.hidden) {
            include(style.stick.radius || this.defaultStickRadius);
        }
        if (style.cross && !style.cross.hidden) {
            include(this.getRadiusFromStyle(atom, style.cross));
        }
        return radius;
    };

    // cross drawing

    /**
     *
     * @param {AtomSpec} atom
     * @param {Record<number, Geometry>} geos
     */
    private drawAtomCross(atom: AtomSpec, geos: Record<number, Geometry>) {
        if (!atom.style.cross)
            return;
        var style = atom.style.cross;
        if (style.hidden)
            return;
        var linewidth = (style.linewidth || GLModel.defaultlineWidth);
        if (!geos[linewidth])
            geos[linewidth] = new Geometry();

        var geoGroup = geos[linewidth].updateGeoGroup(6);

        var delta = this.getRadiusFromStyle(atom, style);

        var points = [[delta, 0, 0], [-delta, 0, 0], [0, delta, 0],
        [0, -delta, 0], [0, 0, delta], [0, 0, -delta]];

        var clickable = atom.clickable || atom.hoverable;
        if (clickable) {
            if (atom.intersectionShape === undefined)
                atom.intersectionShape = { sphere: [], cylinder: [], line: [] };
            // Cross picking lines are fixed offsets from the atom center, not lerp(a1, a2, t).
            this._pickMapComplete = false;
        }

        var c = getColorFromStyle(atom, style);

        var vertexArray = geoGroup.vertexArray;
        var colorArray = geoGroup.colorArray;

        for (var j = 0; j < 6; j++) {

            var offset = geoGroup.vertices * 3;

            geoGroup.vertices++;
            vertexArray[offset] = atom.x + points[j][0];
            vertexArray[offset + 1] = atom.y + points[j][1];
            vertexArray[offset + 2] = atom.z + points[j][2];
            colorArray[offset] = c.r;
            colorArray[offset + 1] = c.g;
            colorArray[offset + 2] = c.b;

            if (clickable) {
                var point = new Vector3(points[j][0], points[j][1], points[j][2]);

                //decrease cross size for selection to prevent misselection from atom overlap
                point.multiplyScalar(0.1);
                point.set(point.x + atom.x, point.y + atom.y, point.z + atom.z);
                atom.intersectionShape.line.push(point);
            }

        }

    };

    private getGoodCross(atom: AtomSpec, atom2: AtomSpec, p1, dir) {
        // get vector 2 different neighboring atom
        //find most divergent neighbor
        var bestv = null;
        var bestlen = -1;
        for (var j = 0, n = atom.bonds.length; j < n; j++) {
            if (atom.bonds[j] != atom2.index) {
                let j2 = atom.bonds[j];
                let atom3 = this.atoms[j2];
                let p3 = new Vector3(atom3.x, atom3.y, atom3.z);

                let dir2 = p3.clone();
                dir2.sub(p1);

                let v = dir2.clone();
                v.cross(dir);
                var l = v.lengthSq();
                if (l > bestlen) {
                    bestlen = l;
                    bestv = v;
                    if (bestlen > 0.1) {
                        return bestv;
                    }
                }
            }
        }
        return bestv;
    };


    //from atom, return a normalized vector v that is orthogonal and along which
    //it is appropraite to draw multiple bonds
    private getSideBondV(atom: AtomSpec, atom2: AtomSpec, i: number) {

        var i2, j2, atom3, p3, dir2;
        var p1 = new Vector3(atom.x, atom.y, atom.z);
        var p2 = new Vector3(atom2.x, atom2.y, atom2.z);
        var dir = p2.clone();
        var v = null;
        dir.sub(p1);


        if (atom.bonds.length === 1) {
            if (atom2.bonds.length === 1) {
                v = dir.clone();
                if (Math.abs(v.x) > 0.0001)
                    v.y += 1;
                else
                    v.x += 1;
            } else {
                // pick a distinct neighbor of atom2 (not atom) to define an offset direction
                atom3 = null;
                for (i2 = 0; i2 < atom2.bonds.length; i2++) {
                    j2 = atom2.bonds[i2];
                    if (j2 !== atom.index) {
                        atom3 = this.atoms[j2];
                        break;
                    }
                }
                if (!atom3) {
                    // degenerate case: no distinct neighbor found
                    v = dir.clone();
                    v.x += 1;
                } else {
                    p3 = new Vector3(atom3.x, atom3.y, atom3.z);
                    dir2 = p3.clone();
                    dir2.sub(p1);
                    v = dir2.clone();
                    v.cross(dir);
                }
            }
        } else {
            v = this.getGoodCross(atom, atom2, p1, dir);

            if (v.lengthSq() < 0.01) {
                var v2 = this.getGoodCross(atom2, atom, p1, dir);
                if (v2 != null) v = v2; //can be null if no other neighbors
            }
        }

        // especially for C#C (triple bond) dir and dir2
        // may be opposites resulting in a zero v
        if (v.lengthSq() < 0.01) {
            v = dir.clone();
            if (Math.abs(v.x) > 0.0001)
                v.y += 1;
            else
                v.x += 1;
        }

        v.cross(dir);
        v.normalize();

        // Canonicalize v direction: always point toward positive x (or y, or z)
        // This ensures consistent results regardless of which neighbor was used
        var threshold = 0.001;
        if (Math.abs(v.x) > threshold) {
            if (v.x < 0) v.negate();
        } else if (Math.abs(v.y) > threshold) {
            if (v.y < 0) v.negate();
        } else if (v.z < 0) {
            v.negate();
        }

        return v;
    };

    private addLine(vertexArray, colorArray, offset, p1: Vector3, p2: Vector3, c1: Color) {
        //make line from p1 to p2, does not incremeant counts
        vertexArray[offset] = p1.x; vertexArray[offset + 1] = p1.y; vertexArray[offset + 2] = p1.z;
        colorArray[offset] = c1.r; colorArray[offset + 1] = c1.g; colorArray[offset + 2] = c1.b;
        vertexArray[offset + 3] = p2.x; vertexArray[offset + 4] = p2.y; vertexArray[offset + 5] = p2.z;
        colorArray[offset + 3] = c1.r; colorArray[offset + 4] = c1.g; colorArray[offset + 5] = c1.b;
    };


    // bonds - both atoms must match bond style
    // standardize on only drawing for lowest to highest
    /**
     *
     * @param {AtomSpec}
     *            atom
     * @param {AtomSpec[]} atoms
     * @param {Record<number,Geometry>} geos
     */
    private drawBondLines(atom: AtomSpec, atoms: AtomSpec[], geos: Record<number, Geometry>) {
        if (!atom.style.line)
            return;
        var style = atom.style.line;
        if (style.hidden)
            return;
        var p1a, p1b, p2a, p2b;
        // have a separate geometry for each linewidth
        var linewidth = (style.linewidth || GLModel.defaultlineWidth);

        if (!geos[linewidth])
            geos[linewidth] = new Geometry();
        /** @type {geometryGroup} */
        var geoGroup = geos[linewidth].updateGeoGroup(6 * atom.bonds.length); //reserve enough space even for triple bonds

        var vertexArray = geoGroup.vertexArray;
        var colorArray = geoGroup.colorArray;

        for (var i = 0; i < atom.bonds.length; i++) {
            var j = atom.bonds[i]; // our neighbor

            var atom2 = atoms[j];
            if (!atom2.style.line)
                continue; // don't sweat the details

            if (atom.index >= atom2.index) // only draw if less, this way we can do multi bonds correctly
                continue;
            var p1 = new Vector3(atom.x, atom.y, atom.z);
            var p2 = new Vector3(atom2.x, atom2.y, atom2.z);
            var mp = p1.clone().add(p2).multiplyScalar(0.5);
            var singleBond = false;

            var atomneedsi = atom.clickable || atom.hoverable;
            var atom2needsi = atom2.clickable || atom2.hoverable;

            if (atomneedsi || atom2needsi) {
                if (atomneedsi) {
                    if (atom.intersectionShape === undefined)
                        atom.intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
                    atom.intersectionShape.line.push(p1);
                    atom.intersectionShape.line.push(mp);
                    this.recordPickPoint(p1, GLModel.PICK_LINE, atom, atom2, 0);
                    this.recordPickPoint(mp, GLModel.PICK_LINE, atom, atom2, 0.5);
                }
                if (atom2needsi) {
                    if (atom2.intersectionShape === undefined)
                        atom2.intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
                    atom2.intersectionShape.line.push(mp);
                    atom2.intersectionShape.line.push(p2);
                    if (!atomneedsi) this.recordPickPoint(mp, GLModel.PICK_LINE, atom, atom2, 0.5);
                    this.recordPickPoint(p2, GLModel.PICK_LINE, atom, atom2, 1);
                }
            }
            var c1 = getColorFromStyle(atom, atom.style.line);
            var c2 = getColorFromStyle(atom2, atom2.style.line);

            if (atom.bondStyles && atom.bondStyles[i]) {
                var bstyle = atom.bondStyles[i];
                if (!bstyle.iswire) {
                    continue;
                }
                if (bstyle.singleBond) singleBond = true;
                if (typeof (bstyle.color1) != "undefined") {
                    c1 = CC.color(bstyle.color1) as Color;
                }
                if (typeof (bstyle.color2) != "undefined") {
                    c2 = CC.color(bstyle.color2) as Color;
                }
            }

            var offset = geoGroup.vertices * 3;
            var mpa, mpb;

            if (atom.bondOrder[i] > 1 && atom.bondOrder[i] < 4 && !singleBond) {
                // Multi-bond lines are drawn as parallel segments OFFSET from the bond axis, so
                // they are not expressible as lerp(a1, a2, t) and cannot be replayed. Flag the
                // model rather than record something wrong. (PDB bond assignment only ever emits
                // order 1, so this does not fire for structures parsed from PDB.)
                this._coordMapComplete = false;
                var v = this.getSideBondV(atom, atom2, i);
                var dir = p2.clone();
                dir.sub(p1);

                if (atom.bondOrder[i] == 2) { //double

                    v.multiplyScalar(0.1);
                    p1a = p1.clone();
                    p1a.add(v);
                    p1b = p1.clone();
                    p1b.sub(v);

                    p2a = p1a.clone();
                    p2a.add(dir);
                    p2b = p1b.clone();
                    p2b.add(dir);

                    if (c1 == c2) {
                        geoGroup.vertices += 4;
                        this.addLine(vertexArray, colorArray, offset, p1a, p2a, c1);
                        this.addLine(vertexArray, colorArray, offset + 6, p1b, p2b, c1);
                    }
                    else {
                        geoGroup.vertices += 8;
                        dir.multiplyScalar(0.5);
                        mpa = p1a.clone();
                        mpa.add(dir);
                        mpb = p1b.clone();
                        mpb.add(dir);

                        this.addLine(vertexArray, colorArray, offset, p1a, mpa, c1);
                        this.addLine(vertexArray, colorArray, offset + 6, mpa, p2a, c2);
                        this.addLine(vertexArray, colorArray, offset + 12, p1b, mpb, c1);
                        this.addLine(vertexArray, colorArray, offset + 18, mpb, p2b, c2);
                    }
                }
                else if (atom.bondOrder[i] == 3) { //triple

                    v.multiplyScalar(0.1);
                    p1a = p1.clone();
                    p1a.add(v);
                    p1b = p1.clone();
                    p1b.sub(v);

                    p2a = p1a.clone();
                    p2a.add(dir);
                    p2b = p1b.clone();
                    p2b.add(dir);

                    if (c1 == c2) {
                        geoGroup.vertices += 6;
                        this.addLine(vertexArray, colorArray, offset, p1, p2, c1);
                        this.addLine(vertexArray, colorArray, offset + 6, p1a, p2a, c1);
                        this.addLine(vertexArray, colorArray, offset + 12, p1b, p2b, c1);
                    }
                    else {
                        geoGroup.vertices += 12;
                        dir.multiplyScalar(0.5);
                        mpa = p1a.clone();
                        mpa.add(dir);
                        mpb = p1b.clone();
                        mpb.add(dir);

                        this.addLine(vertexArray, colorArray, offset, p1, mp, c1);
                        this.addLine(vertexArray, colorArray, offset + 6, mp, p2, c2);
                        this.addLine(vertexArray, colorArray, offset + 12, p1a, mpa, c1);
                        this.addLine(vertexArray, colorArray, offset + 18, mpa, p2a, c2);
                        this.addLine(vertexArray, colorArray, offset + 24, p1b, mpb, c1);
                        this.addLine(vertexArray, colorArray, offset + 30, mpb, p2b, c2);
                    }
                }
            }
            else { //single bond
                if (c1 == c2) {
                    geoGroup.vertices += 2;
                    this.addLine(vertexArray, colorArray, offset, p1, p2, c1);
                    this.recordLineSpan(geos[linewidth], geoGroup, offset, atom, atom2, 0, 1);
                } else {
                    geoGroup.vertices += 4;
                    this.addLine(vertexArray, colorArray, offset, p1, mp, c1);
                    this.addLine(vertexArray, colorArray, offset + 6, mp, p2, c2);
                    this.recordLineSpan(geos[linewidth], geoGroup, offset, atom, atom2, 0, 0.5);
                    this.recordLineSpan(geos[linewidth], geoGroup, offset + 6, atom, atom2, 0.5, 1);
                }

            }
        }

    };

    //sphere drawing
    //See also: drawCylinder
    /**
     *
     * @param {AtomSpec} atom
     * @param {Geometry} geo
     */
    private drawAtomSphere(atom: AtomSpec, geo: Geometry) {

        if (!atom.style.sphere)
            return;
        var style = atom.style.sphere;
        if (style.hidden)
            return;

        var C = getColorFromStyle(atom, style);

        var radius = this.getRadiusFromStyle(atom, style);

        if ((atom.clickable === true || atom.hoverable) && (atom.intersectionShape !== undefined)) {
            const sphere = new Sphere(atom as XYZ, radius);
            atom.intersectionShape.sphere.push(sphere);
            this.recordPickPoint(sphere, GLModel.PICK_SPHERE, atom, atom, 0);
        }

        GLDraw.drawSphere(geo, atom, radius, C);
    };

    /** Register atom shaped click handlers */
    private drawAtomClickSphere(atom: AtomSpec) {

        if (!atom.style.clicksphere)
            return;
        var style = atom.style.clicksphere;
        if (style.hidden)
            return;

        var radius = this.getRadiusFromStyle(atom, style);

        if ((atom.clickable === true || atom.hoverable) && (atom.intersectionShape !== undefined)) {
            const sphere = new Sphere(atom as XYZ, radius);
            atom.intersectionShape.sphere.push(sphere);
            this.recordPickPoint(sphere, GLModel.PICK_SPHERE, atom, atom, 0);
        }
    };

    private drawAtomInstanced(atom: AtomSpec, geo: Geometry) {

        if (!atom.style.sphere)
            return;
        var style = atom.style.sphere;
        if (style.hidden)
            return;

        var radius = this.getRadiusFromStyle(atom, style);
        var C = getColorFromStyle(atom, style);

        var geoGroup = geo.updateGeoGroup(1);
        var startv = geoGroup.vertices;
        var start = startv * 3;
        var vertexArray = geoGroup.vertexArray;
        var colorArray = geoGroup.colorArray;
        var radiusArray = geoGroup.radiusArray;

        vertexArray[start] = atom.x;
        vertexArray[start + 1] = atom.y;
        vertexArray[start + 2] = atom.z;

        colorArray[start] = C.r;
        colorArray[start + 1] = C.g;
        colorArray[start + 2] = C.b;

        radiusArray[startv] = radius;

        if ((atom.clickable === true || atom.hoverable) && (atom.intersectionShape !== undefined)) {
            const sphere = new Sphere(atom as XYZ, radius);
            atom.intersectionShape.sphere.push(sphere);
            this.recordPickPoint(sphere, GLModel.PICK_SPHERE, atom, atom, 0);
        }

        geoGroup.vertices += 1;

    };

    private static ARR_VERTEX = 0;
    private static ARR_NORMAL = 1;
    private static PICK_SPHERE = 0;
    private static PICK_CYL_C1 = 1;
    private static PICK_CYL_C2 = 2;
    private static PICK_LINE = 3;

    // Solve p = a1 + (a2 - a1) * t, returning null when p does not actually lie on that segment.
    // The rejection is the point: multi-bond side offsets emit parallel cylinders beside the
    // bond axis, and silently recording a bogus t for them would corrupt the replay.
    private static solveT(p: XYZ, a1: AtomSpec, a2: AtomSpec): number | null {
        const dx = a2.x - a1.x, dy = a2.y - a1.y, dz = a2.z - a1.z;
        const len2 = dx * dx + dy * dy + dz * dz;
        // Coincident endpoints do not determine t; both ends would otherwise replay at a1.
        if (len2 < 1e-12) return null;
        const t = ((p.x - a1.x) * dx + (p.y - a1.y) * dy + (p.z - a1.z) * dz) / len2;
        const ex = a1.x + dx * t - p.x, ey = a1.y + dy * t - p.y, ez = a1.z + dz * t - p.z;
        if (ex * ex + ey * ey + ez * ez > 1e-6) return null;   // off the axis -> not replayable
        return t;
    }

    // Where the point (x, y, z) falls along a1 -> a2 (0 at a1, 1 at a2), off-axis points
    // included. Null for coincident atoms.
    private static alongT(x: number, y: number, z: number, a1: AtomSpec, a2: AtomSpec): number | null {
        const dx = a2.x - a1.x, dy = a2.y - a1.y, dz = a2.z - a1.z;
        const len2 = dx * dx + dy * dy + dz * dz;
        if (len2 < 1e-12) return null;
        return ((x - a1.x) * dx + (y - a1.y) * dy + (z - a1.z) * dz) / len2;
    }

    // Where the midpoint of from -> to falls along a1 -> a2: which atom's half a stick piece
    // belongs to, even for the side cylinders of a double or triple bond (which solveT rightly
    // refuses to replay).
    private static midT(from: XYZ, to: XYZ, a1: AtomSpec, a2: AtomSpec): number | null {
        return GLModel.alongT((from.x + to.x) / 2, (from.y + to.y) / 2, (from.z + to.z) / 2, a1, a2);
    }

    // A stick-twin piece (a half-stick, or a joint cap) and the atom it belongs to, for
    // syncAtomOpacities() and syncAtomColors(); see _stickAlphaMap.
    private recordStickAlpha(geometry: Geometry, geoGroup: any, startv: number, atom: AtomSpec, stick: boolean) {
        if (!this._stickAlphaMap || !this._coordIndex) return;
        const ai = this._coordIndex.get(atom);
        if (ai !== undefined) this._stickAlphaMap.push({ geometry, geoGroup, startv, atom: ai, stick });
    }

    private recordSpan(geometry: Geometry, geoGroup: any, arr: number, start: number,
                       count: number, a1: AtomSpec, a2: AtomSpec, t: number | null) {
        if (!this._coordMap || !this._coordIndex) return;
        if (t === null) { this._coordMapComplete = false; return; }
        const i1 = this._coordIndex.get(a1), i2 = this._coordIndex.get(a2);
        if (i1 === undefined || i2 === undefined) { this._coordMapComplete = false; return; }
        this._coordMap.push({ geometry, geoGroup, arr, start, count, a1: i1, a2: i2, t });
    }

    // A line segment is two consecutive vertices at t=tA and t=tB along a1->a2. `floatOffset` is
    // the position addLine wrote at, which is a FLOAT index (vertices * 3), not a vertex number.
    private recordLineSpan(geometry: Geometry, geoGroup: any, floatOffset: number,
                           a1: AtomSpec, a2: AtomSpec, tA: number, tB: number) {
        if (!this._coordMap) return;
        const startv = floatOffset / 3;
        this.recordSpan(geometry, geoGroup, GLModel.ARR_VERTEX, startv, 1, a1, a2, tA);
        this.recordSpan(geometry, geoGroup, GLModel.ARR_VERTEX, startv + 1, 1, a1, a2, tB);
    }

    private recordPickPoint(shape: Sphere | Cylinder | Vector3, which: number,
                            a1: AtomSpec, a2: AtomSpec, t: number) {
        if (!this._pickMap || !this._coordIndex) return;
        const i1 = this._coordIndex.get(a1), i2 = this._coordIndex.get(a2);
        if (i1 === undefined || i2 === undefined) { this._pickMapComplete = false; return; }
        this._pickMap.push({ shape, which, a1: i1, a2: i2, t });
    }

    // Returns where this atom's 4 vertices landed so callers can record a coordinate-update
    // map (see _coordMap); callers that don't animate simply ignore the return.
    private drawSphereImposter(geo: Geometry, center: XYZ, radius: number, C: Color, alpha: number=1.0): { geoGroup: any; startv: number; } {
        //create flat square
        var geoGroup = geo.updateGeoGroup(4);
        var i;
        var startv = geoGroup.vertices;
        var start = startv * 3;
        var vertexArray = geoGroup.vertexArray;
        var colorArray = geoGroup.colorArray;

        //use center point for each vertex
        for (i = 0; i < 4; i++) {
            vertexArray[start + 3 * i] = center.x;
            vertexArray[start + 3 * i + 1] = center.y;
            vertexArray[start + 3 * i + 2] = center.z;
        }


        //same colors for all 4 vertices
        var normalArray = geoGroup.normalArray;
        for (i = 0; i < 4; i++) {
            colorArray[start + 3 * i] = C.r;
            colorArray[start + 3 * i + 1] = C.g;
            colorArray[start + 3 * i + 2] = C.b;
        }

        // Stride-1 side array: indexed by VERTEX NUMBER (startv), unlike the stride-3 arrays
        // around it which use the float offset (start = startv*3). Null when this geometry
        // didn't opt into alpha (e.g. stick caps) -- those callers render opaque via the
        // default parameter and no array is touched.
        var alphaArray = geoGroup.alphaArray;
        if (alphaArray) {
            for (i = 0; i < 4; i++) {
                alphaArray[startv + i] = alpha;
            }
        }

        normalArray[start + 0] = -radius;
        normalArray[start + 1] = radius;
        normalArray[start + 2] = 0;

        normalArray[start + 3] = -radius;
        normalArray[start + 4] = -radius;
        normalArray[start + 5] = 0;

        normalArray[start + 6] = radius;
        normalArray[start + 7] = -radius;
        normalArray[start + 8] = 0;

        normalArray[start + 9] = radius;
        normalArray[start + 10] = radius;
        normalArray[start + 11] = 0;

        geoGroup.vertices += 4;

        //two faces
        var faceArray = geoGroup.faceArray;
        var faceoffset = geoGroup.faceidx; //not number faces, but index
        faceArray[faceoffset + 0] = startv;
        faceArray[faceoffset + 1] = startv + 1;
        faceArray[faceoffset + 2] = startv + 2;
        faceArray[faceoffset + 3] = startv + 2;
        faceArray[faceoffset + 4] = startv + 3;
        faceArray[faceoffset + 5] = startv;
        geoGroup.faceidx += 6;

        return { geoGroup: geoGroup, startv: startv };
    };

    //dkoes -  code for sphere imposters
    private drawAtomImposter(atom: AtomSpec, geo: Geometry) {

        if (!atom.style.sphere)
            return;
        var style = atom.style.sphere;
        if (style.hidden)
            return;

        var radius = this.getRadiusFromStyle(atom, style);
        var C = getColorFromStyle(atom, style);
        var alpha = (style.opacity !== undefined) ? parseFloat(style.opacity as any) : 1.0;
        // The twin exists only when this model's sphere opacities disagree (see
        // _transSphereGeo), so when every atom shares one value this cannot fire and the
        // whole model renders through the legacy material path exactly as it always has.
        if (alpha < 1.0 && this._transSphereGeo) {
            geo = this._transSphereGeo;
        }

        if ((atom.clickable === true || atom.hoverable) && (atom.intersectionShape !== undefined)) {
            const sphere = new Sphere(atom as XYZ, radius);
            atom.intersectionShape.sphere.push(sphere);
            this.recordPickPoint(sphere, GLModel.PICK_SPHERE, atom, atom, 0);
        }

        var placed = this.drawSphereImposter(geo, atom as XYZ, radius, C, alpha);

        // All 4 billboard vertices sit on the atom centre: the degenerate span a1 === a2, t = 0.
        // `geo` here is already the resolved target -- opaque sphereGeometry or the translucent
        // twin -- so the map stays correct across the per-atom opacity split.
        this.recordSpan(geo, placed.geoGroup, GLModel.ARR_VERTEX, placed.startv, 4, atom, atom, 0);
        if (this._sphereRadiusMap && this._coordIndex) {
            const ai = this._coordIndex.get(atom);
            if (ai !== undefined) this._sphereRadiusMap.push({ geometry: geo, geoGroup: placed.geoGroup, startv: placed.startv, radius, atom: ai });
            if (ai !== undefined && geo.alpha && this._sphereAlphaMap)
                this._sphereAlphaMap.push({ geometry: geo, geoGroup: placed.geoGroup, startv: placed.startv, atom: ai });
        }
    };

    // 3D-aware ring imposter using analytical annulus test.
    // Encodes the ring plane normal so the fragment shader can project
    // correctly when the ring is tilted relative to the camera.
    //
    // Encoding (4 vertices per ring):
    //   position  = ring center (same for all 4)
    //   normal    = ringNormal * minorR  (direction = ring normal, length = minorR)
    //   color     = (r, g, ±b)  sign(b) = Y billboard corner
    //   radius    = ±outerR     sign    = X billboard corner
    private drawRingImposter(geo: Geometry, center: XYZ, ringNormal: XYZ,
                             majorRadius: number, minorRadius: number, C: Color) {
        var geoGroup = geo.updateGeoGroup(4);
        var startv = geoGroup.vertices;
        var start = startv * 3;
        var vertexArray = geoGroup.vertexArray;
        var colorArray = geoGroup.colorArray;
        var normalArray = geoGroup.normalArray;
        var radiusArray = geoGroup.radiusArray;
        var outerR = majorRadius + minorRadius;

        // All 4 vertices share the same center position
        for (var i = 0; i < 4; i++) {
            vertexArray[start + 3 * i] = center.x;
            vertexArray[start + 3 * i + 1] = center.y;
            vertexArray[start + 3 * i + 2] = center.z;
        }

        // Normal = ringNormal scaled by minorR (direction + magnitude encoding)
        var scaledNx = ringNormal.x * minorRadius;
        var scaledNy = ringNormal.y * minorRadius;
        var scaledNz = ringNormal.z * minorRadius;
        for (var i = 0; i < 4; i++) {
            normalArray[start + 3 * i] = scaledNx;
            normalArray[start + 3 * i + 1] = scaledNy;
            normalArray[start + 3 * i + 2] = scaledNz;
        }

        // Color: RGB with sign of blue encoding Y billboard corner
        //   vertices 0,3: +b (Y = +outerR)
        //   vertices 1,2: -b (Y = -outerR)
        var b = Math.abs(C.b);
        if (b < 0.0001) b = 0.0001; // ensure nonzero so sign is meaningful
        colorArray[start + 0] = C.r;
        colorArray[start + 1] = C.g;
        colorArray[start + 2] = b;       // vertex 0: Y+

        colorArray[start + 3] = C.r;
        colorArray[start + 4] = C.g;
        colorArray[start + 5] = -b;      // vertex 1: Y-

        colorArray[start + 6] = C.r;
        colorArray[start + 7] = C.g;
        colorArray[start + 8] = -b;      // vertex 2: Y-

        colorArray[start + 9] = C.r;
        colorArray[start + 10] = C.g;
        colorArray[start + 11] = b;      // vertex 3: Y+

        // Radius: ±outerR, sign encodes X billboard corner
        //   vertices 0,1: -outerR (X = -outerR)
        //   vertices 2,3: +outerR (X = +outerR)
        radiusArray[startv + 0] = -outerR;  // vertex 0: X-
        radiusArray[startv + 1] = -outerR;  // vertex 1: X-
        radiusArray[startv + 2] = outerR;   // vertex 2: X+
        radiusArray[startv + 3] = outerR;   // vertex 3: X+

        geoGroup.vertices += 4;

        // Two faces
        var faceArray = geoGroup.faceArray;
        var faceoffset = geoGroup.faceidx;
        faceArray[faceoffset + 0] = startv;
        faceArray[faceoffset + 1] = startv + 1;
        faceArray[faceoffset + 2] = startv + 2;
        faceArray[faceoffset + 3] = startv + 2;
        faceArray[faceoffset + 4] = startv + 3;
        faceArray[faceoffset + 5] = startv;
        geoGroup.faceidx += 6;
    };

    /**
     * Calculate dashed line segments along a bond, with proper centering and two-color support.
     *
     * The dashes are centered along the bond using the pattern:
     *   [halfGap]-[dash]-[gap]-[dash]-[gap]-...-[dash]-[halfGap]
     *
     * For two-color bonds, the first half of dashes use colors[0], second half use colors[1].
     */
    private calculateDashes(from: XYZ, to: XYZ, radius: number, dashLength: number, gapLength: number, colors?: Color[]) {
        // Changing bond length changes the dash count and spacing, not just their positions.
        this._coordMapComplete = false;
        this._pickMapComplete = false;
        const dx = to.x - from.x;
        const dy = to.y - from.y;
        const dz = to.z - from.z;
        const bondLength = Math.sqrt(dx * dx + dy * dy + dz * dz);

        // Handle degenerate case: zero or near-zero length bond
        if (bondLength < 0.001) {
            return [{
                from: new Vector3(from.x, from.y, from.z),
                to: new Vector3(to.x, to.y, to.z),
                color: colors?.[0] ?? null
            }];
        }

        // Clamp inputs to valid ranges
        radius = Math.max(radius, 0);
        dashLength = Math.max(dashLength, 0.001);

        // Effective gap includes cylinder radius on each side to prevent visual overlap
        const effectiveGap = Math.max(gapLength, 0) + 2 * radius;

        // Minimum padding at each end to prevent dashes from touching bond endpoints
        const endPadding = effectiveGap / 2;
        const drawableLength = bondLength - 2 * endPadding;

        // If drawable region is too small, just draw a single segment
        if (drawableLength < dashLength) {
            return [{
                from: new Vector3(from.x, from.y, from.z),
                to: new Vector3(to.x, to.y, to.z),
                color: colors?.[0] ?? null
            }];
        }

        // Calculate how many dashes fit in the drawable region
        const numDashes = Math.floor((drawableLength - dashLength) / (dashLength + effectiveGap)) + 1;
        const totalDashLength = numDashes * dashLength;

        // Redistribute remaining space evenly as gaps within drawable region
        // Pattern: [dash][gap][dash][gap]...[dash]
        // Number of gaps between dashes = numDashes - 1
        // We want to center this pattern within drawableLength
        const totalInternalGaps = numDashes > 1 ? numDashes - 1 : 0;
        const remainingSpace = drawableLength - totalDashLength;
        const internalGap = totalInternalGaps > 0 ? remainingSpace / (totalInternalGaps + 1) : remainingSpace;
        const halfGap = internalGap / 2;

        // Normalized direction vector
        const dirX = dx / bondLength;
        const dirY = dy / bondLength;
        const dirZ = dz / bondLength;

        const segments: Array<{ from: Vector3; to: Vector3; color: Color | null }> = [];

        // Start after endPadding + halfGap to center dashes in drawable region
        const startPosition = endPadding + halfGap;

        for (let i = 0; i < numDashes; i++) {
            const startOffset = startPosition + i * (dashLength + internalGap);
            const endOffset = startOffset + dashLength;

            const dashStart = new Vector3(
                from.x + dirX * startOffset,
                from.y + dirY * startOffset,
                from.z + dirZ * startOffset
            );
            const dashEnd = new Vector3(
                from.x + dirX * endOffset,
                from.y + dirY * endOffset,
                from.z + dirZ * endOffset
            );

            // Two-color support: first half uses colors[0], second half uses colors[1]
            const useSecondColor = colors && colors.length > 1 && i >= numDashes / 2;
            const color = useSecondColor ? colors[1] : (colors?.[0] ?? null);

            segments.push({ from: dashStart, to: dashEnd, color });
        }

        return segments;
    }

    // Calculate segments for solid two-color bonds (split at midpoint)
    private calculateTwoColorSegments(from: XYZ, to: XYZ, colors: Color[]) {
        const segments = [];
        if (colors.length <= 1) {
            segments.push({ from: new Vector3(from.x, from.y, from.z), to: new Vector3(to.x, to.y, to.z), color: colors[0] });
        } else {
            const mp = new Vector3((from.x + to.x) / 2, (from.y + to.y) / 2, (from.z + to.z) / 2);
            segments.push({ from: new Vector3(from.x, from.y, from.z), to: mp, color: colors[0] });
            segments.push({ from: mp, to: new Vector3(to.x, to.y, to.z), color: colors[1] });
        }
        return segments;
    }

    // BFS for the smallest ring containing the bond (atomIdx1–atomIdx2).
    // Results are cached per render pass in _ringCache.
    private findSmallestRing(atomIdx1: number, atomIdx2: number, maxRingSize: number = 8): number[] | null {
        const lo = atomIdx1 < atomIdx2 ? atomIdx1 : atomIdx2;
        const hi = atomIdx1 < atomIdx2 ? atomIdx2 : atomIdx1;
        const cacheKey = lo + "," + hi;
        if (this._ringCache.has(cacheKey)) return this._ringCache.get(cacheKey);

        const queue: number[][] = [[atomIdx1]];
        const visited = new Set<number>([atomIdx1]);

        while (queue.length > 0) {
            const path = queue.shift();
            const current = path[path.length - 1];

            // Ring would be path.length atoms + the direct bond back
            if (path.length >= maxRingSize) continue;

            const atom = this.atoms[current];
            if (!atom || !atom.bonds) continue;

            for (let i = 0; i < atom.bonds.length; i++) {
                const neighbor = atom.bonds[i];

                // Skip the direct bond between the two endpoints
                if (current === atomIdx1 && neighbor === atomIdx2) continue;
                if (current === atomIdx2 && neighbor === atomIdx1) continue;

                if (neighbor === atomIdx2 && path.length >= 2) {
                    const ring = [...path, atomIdx2];
                    this._ringCache.set(cacheKey, ring);
                    return ring;
                }

                if (!visited.has(neighbor)) {
                    visited.add(neighbor);
                    queue.push([...path, neighbor]);
                }
            }
        }

        this._ringCache.set(cacheKey, null);
        return null;
    }

    // Choose which side of a multi-bond gets the dashed line.
    // For ring bonds, places dashes toward the ring interior; otherwise falls back
    // to the neighbor-centroid heuristic.
    private chooseDashedSide(atom: AtomSpec, atom2: AtomSpec, p1: Vector3, p2: Vector3, v: Vector3): boolean {
        const ring = this.findSmallestRing(atom.index, atom2.index);

        if (ring && ring.length >= 3) {
            // Bond is in a ring - use ring centroid for dash side
            const centroid = new Vector3(0, 0, 0);
            for (let ri = 0; ri < ring.length; ri++) {
                const ra = this.atoms[ring[ri]];
                centroid.x += ra.x;
                centroid.y += ra.y;
                centroid.z += ra.z;
            }
            centroid.multiplyScalar(1.0 / ring.length);

            const mid = new Vector3().addVectors(p1, p2).multiplyScalar(0.5);
            const toRing = new Vector3(
                centroid.x - mid.x,
                centroid.y - mid.y,
                centroid.z - mid.z
            );

            const dot = v.x * toRing.x + v.y * toRing.y + v.z * toRing.z;
            const vLen = Math.sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
            const toLen = Math.sqrt(toRing.x * toRing.x + toRing.y * toRing.y + toRing.z * toRing.z);

            if (toLen >= 0.001 && Math.abs(dot) >= 0.05 * vLen * toLen) {
                return dot > 0;
            }
            // Ring centroid is nearly on the bond axis - fall back to neighbor heuristic
        }

        // No ring or degenerate ring geometry - use neighbor heuristic
        return this.chooseDashedPlusV(atom, atom2, p1, p2, v);
    }

    // Determine which side of a multi-bond should have the dashed line.
    // Returns true if dashed should be on the +v side (toward neighbors).
    // Uses immediate neighbor positions for stability across conformations.
    private chooseDashedPlusV(atom: AtomSpec, atom2: AtomSpec, p1: Vector3, p2: Vector3, v: Vector3) {
        const neighborCenter = new Vector3(0, 0, 0);
        let count = 0;

        // Add atom's neighbors (except atom2)
        for (let i = 0; i < atom.bonds.length; i++) {
            if (atom.bonds[i] === atom2.index) continue;
            const neighbor = this.atoms[atom.bonds[i]];
            if (neighbor) {
                neighborCenter.x += neighbor.x;
                neighborCenter.y += neighbor.y;
                neighborCenter.z += neighbor.z;
                count++;
            }
        }

        // Add atom2's neighbors (except atom)
        for (let i = 0; i < atom2.bonds.length; i++) {
            if (atom2.bonds[i] === atom.index) continue;
            const neighbor = this.atoms[atom2.bonds[i]];
            if (neighbor) {
                neighborCenter.x += neighbor.x;
                neighborCenter.y += neighbor.y;
                neighborCenter.z += neighbor.z;
                count++;
            }
        }

        if (count === 0) return false;
        neighborCenter.multiplyScalar(1.0 / count);

        const mid = new Vector3().addVectors(p1, p2).multiplyScalar(0.5);
        const toNeighbors = new Vector3(
            neighborCenter.x - mid.x,
            neighborCenter.y - mid.y,
            neighborCenter.z - mid.z
        );

        const dot = v.x * toNeighbors.x + v.y * toNeighbors.y + v.z * toNeighbors.z;

        // If nearly perpendicular, use canonical v direction
        const vLen = Math.sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
        const toLen = Math.sqrt(toNeighbors.x * toNeighbors.x + toNeighbors.y * toNeighbors.y + toNeighbors.z * toNeighbors.z);

        if (toLen < 0.001 || Math.abs(dot) < 0.1 * vLen * toLen) {
            return false; // Use canonical v direction
        }

        return dot > 0;
    }

    // Draw a torus inside the aromatic ring that contains this bond.
    // Each ring is drawn once per render pass (deduplicated by sorted atom indices).
    private drawAromaticRingTorus(atom: AtomSpec, atom2: AtomSpec, geo: Geometry, bondR: number, color: Color) {
        const ring = this.findSmallestRing(atom.index, atom2.index);
        if (!ring || ring.length < 3) return;

        const ringKey = ring.slice().sort((a, b) => a - b).join(",");
        if (this._drawnAromaticRings.has(ringKey)) return;
        this._drawnAromaticRings.add(ringKey);

        // centroid
        const centroid = new Vector3(0, 0, 0);
        for (let ri = 0; ri < ring.length; ri++) {
            const ra = this.atoms[ring[ri]];
            centroid.x += ra.x;
            centroid.y += ra.y;
            centroid.z += ra.z;
        }
        centroid.multiplyScalar(1.0 / ring.length);

        // ring-plane normal (Newell's method)
        const normal = new Vector3(0, 0, 0);
        for (let ri = 0; ri < ring.length; ri++) {
            const cur = this.atoms[ring[ri]];
            const next = this.atoms[ring[(ri + 1) % ring.length]];
            normal.x += (cur.y - next.y) * (cur.z + next.z);
            normal.y += (cur.z - next.z) * (cur.x + next.x);
            normal.z += (cur.x - next.x) * (cur.y + next.y);
        }
        const nLen = Math.sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
        if (nLen < 1e-4) return; // degenerate (collinear) ring
        normal.multiplyScalar(1.0 / nLen);

        // average distance from centroid to ring atoms
        let avgDist = 0;
        let maxSphereR = 0;
        for (let ri = 0; ri < ring.length; ri++) {
            const ra = this.atoms[ring[ri]];
            const dx = ra.x - centroid.x;
            const dy = ra.y - centroid.y;
            const dz = ra.z - centroid.z;
            avgDist += Math.sqrt(dx * dx + dy * dy + dz * dz);
            if (ra.style?.sphere && !ra.style.sphere.hidden && ra.style.sphere.radius) {
                const sr = this.getRadiusFromStyle(ra, ra.style.sphere);
                if (sr > maxSphereR) maxSphereR = sr;
            }
        }
        avgDist /= ring.length;

        const minorRadius = bondR * 0.5;
        // Two clearance constraints:
        // 1) Bond sticks: torus outer edge + bondR gap < apothem
        //    majorRadius + minorRadius + bondR < apothem
        // 2) Atom spheres: torus outer edge + bondR gap < avgDist - sphereR
        //    majorRadius + minorRadius + bondR < avgDist - sphereR
        const apothem = avgDist * Math.cos(Math.PI / ring.length);
        const bondLimit = apothem - minorRadius - 2 * bondR;
        const sphereLimit = avgDist - minorRadius - maxSphereR - bondR;
        const majorRadius = Math.max(minorRadius, Math.min(bondLimit, sphereLimit));

        if (geo.imposter) {
            this.drawRingImposter(geo, centroid, normal, majorRadius, minorRadius, color);
        } else {
            GLDraw.drawTorus(geo, centroid, normal, majorRadius, minorRadius, color);
        }
    }

    static drawStickImposter(geo: Geometry, from: XYZ, to: XYZ, radius: number, color: Color, fromCap: CAP = 0, toCap: CAP = 0) {
        // Per-atom stick opacity: a piece of a bond that touches a translucent stick atom belongs
        // to the atom whose half its midpoint lies in. A translucent atom's piece goes to the
        // stick twin, carrying that atom's opacity; an opaque atom's piece stays in this mesh.
        const ctx = GLModel._bondCtx;
        const ofBond = ctx !== null && ctx.geometry === geo;
        let owner: AtomSpec | null = null, alpha = 1.0;
        if (ofBond && ctx.twin) {
            const t = GLModel.midT(from, to, ctx.a1, ctx.a2);
            // a piece centred on the bond midpoint (the middle dash of an odd count) goes with
            // a1, the atom calculateDashes colors it by
            const first = t === null || t < 0.5 + 1e-6;
            alpha = first ? ctx.alpha1 : ctx.alpha2;
            if (alpha < 1.0) {
                owner = first ? ctx.a1 : ctx.a2;
                geo = ctx.twin;
            }
        }

        //we need the four corners - two have from coord, two have to coord, the normal
        //is the opposing point, from which we can get the normal and length
        //also need the radius
        var geoGroup = geo.updateGeoGroup(4);
        var startv = geoGroup.vertices;
        var start = startv * 3;
        var vertexArray = geoGroup.vertexArray;
        var colorArray = geoGroup.colorArray;
        var radiusArray = geoGroup.radiusArray;
        var normalArray = geoGroup.normalArray;
        //encode extra bits of information in the color
        var r = color.r;
        var g = color.g;
        var b = color.b;

        var negateColor = function (c) {
            //set sign bit
            var n = -c;
            if (n == 0) n = -0.0001;
            return n;
        };

        // Sticks always draw rounded caps, with one exception, set in color. THE CUT END
        // (per-atom stick opacity): a bond the stick twin splits takes no cap at its midpoint,
        // where its other half begins. A translucent half is open there: both halves lie on one
        // cylinder, so a ray meets exactly one of them, where a rounded end would show through
        // the other half as a bead. An opaque half ends flat, the face a half-opaque rod shows
        // through its faded half. At the atoms every stick keeps its rounded end, as always, and
        // legacy sticks are never cut. The flag is the sign of red (the `from` end) or green
        // (the `to` end); the stick shader cuts a flagged end, open where the piece is
        // translucent and flat where it is opaque. The midpoint is read off the emitted points,
        // as the coordinate fast path below does: the side cylinders of a double or triple bond
        // are offset perpendicular to the bond, so their inner ends still fall at exactly 0.5
        // along it, and dashes, which are centred on the midpoint, never end there.
        if (ofBond && ctx.twin) {
            const atMid = (p: XYZ) => {
                const t = GLModel.alongT(p.x, p.y, p.z, ctx.a1, ctx.a2);
                return t !== null && Math.abs(t - 0.5) < 1e-6;
            };
            if (atMid(from)) r = negateColor(r);
            if (atMid(to)) g = negateColor(g);
        }

        //4 vertices, distinguish between p1 and p2 with neg blue
        var pos = start;
        for (var i = 0; i < 4; i++) {
            vertexArray[pos] = from.x;
            normalArray[pos] = to.x;
            colorArray[pos] = r;
            pos++;
            vertexArray[pos] = from.y;
            normalArray[pos] = to.y;
            colorArray[pos] = g;
            pos++;
            vertexArray[pos] = from.z;
            normalArray[pos] = to.z;
            if (i < 2)
                colorArray[pos] = b;
            else
                colorArray[pos] = negateColor(b);
            pos++;
        }

        geoGroup.vertices += 4;

        if (owner) {
            const alphaArray = geoGroup.alphaArray;
            for (let k = 0; k < 4; k++) alphaArray[startv + k] = alpha;
            ctx.model.recordStickAlpha(geo, geoGroup, startv, owner, true);
        }

        radiusArray[startv] = -radius;
        radiusArray[startv + 1] = radius;
        radiusArray[startv + 2] = -radius;
        radiusArray[startv + 3] = radius;

        //two faces
        var faceArray = geoGroup.faceArray;
        var faceoffset = geoGroup.faceidx; //not number faces, but index
        faceArray[faceoffset + 0] = startv;
        faceArray[faceoffset + 1] = startv + 1;
        faceArray[faceoffset + 2] = startv + 2;
        faceArray[faceoffset + 3] = startv + 2;
        faceArray[faceoffset + 4] = startv + 3;
        faceArray[faceoffset + 5] = startv;
        geoGroup.faceidx += 6;

        // Record both endpoints for the coordinate fast path. `from` lives in the vertex array
        // and `to` in the normal array -- that is simply how this imposter encodes a cylinder,
        // so both are position data and both have to move when the atoms do. Solving t from the
        // emitted points (rather than threading it down) also handles color-split half-bonds.
        // Dashed and offset bonds separately disable replay: their layout is not fixed.
        // `geo` is the resolved target here, so a piece routed to the stick twin moves there.
        if (ofBond) {
            ctx.model.recordSpan(geo, geoGroup, GLModel.ARR_VERTEX, startv, 4,
                ctx.a1, ctx.a2, GLModel.solveT(from, ctx.a1, ctx.a2));
            ctx.model.recordSpan(geo, geoGroup, GLModel.ARR_NORMAL, startv, 4,
                ctx.a1, ctx.a2, GLModel.solveT(to, ctx.a1, ctx.a2));
        }
    };

    // draws cylinders and small spheres (at bond radius)
    private drawBondSticks(atom: AtomSpec, atoms: AtomSpec[], geo: Geometry, torusGeo?: Geometry) {
        if (!atom.style.stick)
            return;
        var style = atom.style.stick;
        if (style.hidden)
            return;

        var atomBondR = style.radius || this.defaultStickRadius;
        var doubleBondScale = style.doubleBondScaling || 0.4;
        var tripleBondScale = style.tripleBondScaling || 0.25;

        const bondDashLength = style.dashedBondConfig?.dashLength || 0.1;
        const bondGapLength = style.dashedBondConfig?.gapLength || 0.25;
        const aromaticStyle = style.aromaticStyle || "dashed";

        var bondR = atomBondR;
        var atomSingleBond = style.singleBonds || false;
        var atomDashedBonds = style.dashedBonds || false;
        var fromCap = 0, toCap = 0;
        var atomneedsi, atom2needsi, i, singleBond;
        var cylinder1a, cylinder1b, cylinder1c, cylinder2a, cylinder2b, cylinder2c;

        var atomColor = getColorFromStyle(atom, style);
        var mp, mp2, mp3;

        if (!atom.capDrawn && atom.bonds.length < 4)
            fromCap = 2;

        // Get custom colors from dashedBondConfig if specified
        const solidColor = style.dashedBondConfig?.solidColor ? CC.color(style.dashedBondConfig.solidColor) as Color : null;
        const dashedColor = style.dashedBondConfig?.dashedColor ? CC.color(style.dashedBondConfig.dashedColor) as Color : null;

        const selectCylDrawMethod = (bondOrder) => {
            const drawMethod = geo.imposter ? GLModel.drawStickImposter : GLDraw.drawCylinder;

            if (!atomDashedBonds && bondOrder % 1 === 0) {
                // Integer bond order - solid
                return (geo, from, to, radius, color1, color2, fromCap = 0, toCap = 0) => {
                    if (!color2 || color1 === color2) {
                        drawMethod(geo, from, to, radius, color1, fromCap, toCap);
                    } else {
                        const segments = this.calculateTwoColorSegments(from, to, [color1, color2]);
                        for (let si = 0; si < segments.length; si++) {
                            const seg = segments[si];
                            const fc = (si === 0) ? fromCap : 0;
                            const tc = (si === segments.length - 1) ? toCap : 0;
                            drawMethod(geo, seg.from, seg.to, radius, seg.color, fc, tc);
                        }
                    }
                };
            }

            // Fractional bond order - dashed
            return (geo, from, to, radius, color1, color2, fromCap = 0, toCap = 0) => {
                const colors = color2 ? [color1, color2] : [color1];
                const segments = this.calculateDashes(from, to, radius, bondDashLength, bondGapLength, colors);
                segments.forEach(segment => {
                    drawMethod(geo, segment.from, segment.to, radius, segment.color, fromCap, toCap);
                });
            };
        };

        for (i = 0; i < atom.bonds.length; i++) {
            const rawBondOrder = atom.bondOrder[i];
            const isAromatic = rawBondOrder === 4;
            let renderBondOrder: number;
            if (isAromatic) {
                // "circle" and "inset" keep the main bond on the atom centers.
                // "dashed" draws one solid + one dashed bond (1.5 order)
                renderBondOrder = (aromaticStyle === "circle" || aromaticStyle === "inset") ? 1 : 1.5;
            } else {
                renderBondOrder = rawBondOrder;
            }

            const j = atom.bonds[i]; // our neighbor
            const atom2 = atoms[j]; //parsePDB, etc should only add defined bonds
            mp = mp2 = mp3 = null;
            if (atom.index < atom2.index) {// only draw if less, this
                // lets us combine
                // cylinders of the same
                // color
                toCap = 0;
                const style2 = atom2.style;
                if (!style2.stick || style2.stick.hidden)
                    continue; // don't sweat the details

                let C1 = atomColor;
                let C2 = getColorFromStyle(atom2, style2.stick);

                //support bond specific styles
                bondR = atomBondR;
                singleBond = atomSingleBond;
                const bstyle = atom.bondStyles?.[i];
                if (bstyle) {
                    if (bstyle.iswire) {
                        continue;
                    }
                    if (bstyle.radius) bondR = bstyle.radius;
                    if (bstyle.singleBond) singleBond = true;
                    if (typeof (bstyle.color1) != "undefined") {
                        C1 = CC.color(bstyle.color1) as Color;
                    }
                    if (typeof (bstyle.color2) != "undefined") {
                        C2 = CC.color(bstyle.color2) as Color;
                    }
                }
                // Resolve this override before choosing solid or dashed geometry.
                if (singleBond) renderBondOrder = 1;
                const drawCyl = selectCylDrawMethod(renderBondOrder);
                const insetAromatic = isAromatic && aromaticStyle === "inset" && !singleBond;
                const p1 = new Vector3(atom.x, atom.y, atom.z);
                const p2 = new Vector3(atom2.x, atom2.y, atom2.z);

                // Per-atom stick opacity: a bond touching a translucent stick atom is always drawn
                // as two halves, so drawStickImposter can route each by its own atom, and either
                // half can fade on its own later (syncAtomOpacities), even from equal starting
                // values. Distinct color objects are what make the cylinder writers split a bond.
                const alpha1 = (style.opacity !== undefined) ? parseFloat(style.opacity as any) : 1.0;
                const alpha2 = (style2.stick.opacity !== undefined) ? parseFloat(style2.stick.opacity as any) : 1.0;
                const twin = (this._transStickGeo && (alpha1 < 1.0 || alpha2 < 1.0)) ? this._transStickGeo : null;
                if (twin && C1 === C2) C2 = C2.clone();

                // Tell the imposter writer which atoms the cylinders it is about to emit belong
                // to. Cleared at the end of this bond so nothing else can pick up a stale pair.
                GLModel._bondCtx = { model: this, geometry: geo, a1: atom, a2: atom2, twin, alpha1, alpha2 };

                // Determine colors and dash geometry for solid/dashed portions
                // Priority: per-bond dashedBondConfig > per-bond color1/color2 > global dashedBondConfig > atom color
                const perBondSolid = bstyle?.dashedBondConfig?.solidColor ? CC.color(bstyle.dashedBondConfig.solidColor) as Color : null;
                const perBondDashed = bstyle?.dashedBondConfig?.dashedColor ? CC.color(bstyle.dashedBondConfig.dashedColor) as Color : null;
                const hasPerBondColor = bstyle && (typeof bstyle.color1 !== "undefined" || typeof bstyle.color2 !== "undefined");
                const solid1 = perBondSolid || (hasPerBondColor ? C1 : (solidColor || C1));
                let solid2 = perBondSolid || (hasPerBondColor ? C2 : (solidColor || C2));
                if (twin && solid2 === solid1) solid2 = solid2.clone();   // a shared solid color is split too
                const dashed1 = perBondDashed || (hasPerBondColor ? C1 : (dashedColor || C1));
                const dashed2 = perBondDashed || (hasPerBondColor ? C2 : (dashedColor || C2));
                const perBondDashLength = bstyle?.dashedBondConfig?.dashLength || bondDashLength;
                const perBondGapLength = bstyle?.dashedBondConfig?.gapLength || bondGapLength;

                // draw cylinders
                if (renderBondOrder <= 1 || singleBond || renderBondOrder > 3) {

                    if (renderBondOrder < 1) bondR *= renderBondOrder;
                    if (!atom2.capDrawn && atom2.bonds.length < 4)
                        toCap = 2;

                    const isDashed = renderBondOrder % 1 !== 0;
                    const colA = insetAromatic ? solid1 : isDashed ? dashed1 : C1;
                    const colB = insetAromatic ? solid2 : isDashed ? dashed2 : C2;

                    drawCyl(geo, p1, p2, bondR, colA, colB, fromCap, toCap);

                    atomneedsi = atom.clickable || atom.hoverable;
                    atom2needsi = atom2.clickable || atom2.hoverable;

                    if (atomneedsi || atom2needsi) {
                        if (!mp) mp = new Vector3().addVectors(p1, p2).multiplyScalar(0.5);
                        if (atomneedsi) {
                            var cylinder1 = new Cylinder(p1, mp, bondR);
                            var sphere1 = new Sphere(p1, bondR);
                            atom.intersectionShape.cylinder.push(cylinder1);
                            atom.intersectionShape.sphere.push(sphere1);
                            this.recordPickPoint(cylinder1, GLModel.PICK_CYL_C1, atom, atom2, 0);
                            this.recordPickPoint(cylinder1, GLModel.PICK_CYL_C2, atom, atom2, 0.5);
                            this.recordPickPoint(sphere1, GLModel.PICK_SPHERE, atom, atom, 0);
                        }
                        if (atom2needsi) {
                            var cylinder2 = new Cylinder(p2, mp, bondR);
                            var sphere2 = new Sphere(p2, bondR);
                            atom2.intersectionShape.cylinder.push(cylinder2);
                            atom2.intersectionShape.sphere.push(sphere2);
                            this.recordPickPoint(cylinder2, GLModel.PICK_CYL_C1, atom, atom2, 1);
                            this.recordPickPoint(cylinder2, GLModel.PICK_CYL_C2, atom, atom2, 0.5);
                            this.recordPickPoint(sphere2, GLModel.PICK_SPHERE, atom2, atom2, 0);
                        }
                    }

                    if (insetAromatic) {
                        // Side dashes depend on ring geometry and must be rebuilt when atoms move.
                        this._coordMapComplete = false;
                        this._pickMapComplete = false;
                        const offset = this.getSideBondV(atom, atom2, i);
                        const inward = bstyle?.dashedBondFlip ?? this.chooseDashedSide(atom, atom2, p1, p2, offset);
                        offset.multiplyScalar((inward ? 1 : -1) * 1.5 * bondR);
                        const start = p1.clone().add(offset), end = p2.clone().add(offset);
                        const dir = p2.clone().sub(p1);
                        const dashRadius = 0.4 * bondR;
                        const configuredDashes = bstyle?.dashedBondConfig?.dashLength !== undefined
                            || bstyle?.dashedBondConfig?.gapLength !== undefined
                            || style.dashedBondConfig?.dashLength !== undefined
                            || style.dashedBondConfig?.gapLength !== undefined;
                        const segments = configuredDashes
                            ? this.calculateDashes(start, end, dashRadius, perBondDashLength, perBondGapLength, [dashed1, dashed2])
                            : [
                                {from: start.clone().add(dir.clone().multiplyScalar(0.24)),
                                    to: start.clone().add(dir.clone().multiplyScalar(0.44)), color: dashed1},
                                {from: start.clone().add(dir.clone().multiplyScalar(0.56)),
                                    to: start.clone().add(dir.clone().multiplyScalar(0.76)), color: dashed2}
                            ];
                        const drawDash = geo.imposter ? GLModel.drawStickImposter : GLDraw.drawCylinder;
                        for (const segment of segments) {
                            drawDash(geo, segment.from, segment.to, dashRadius, segment.color, 2, 2);
                            const t = GLModel.midT(segment.from, segment.to, atom, atom2);
                            const owner = t === null || t < 0.5 + 1e-6 ? atom : atom2;
                            if (owner.clickable || owner.hoverable) {
                                owner.intersectionShape.cylinder.push(new Cylinder(segment.from, segment.to, dashRadius));
                                owner.intersectionShape.sphere.push(new Sphere(segment.from, dashRadius), new Sphere(segment.to, dashRadius));
                            }
                        }
                    } else if (isAromatic && aromaticStyle === "circle" && !singleBond) {
                        // A degenerate ring may emit no torus now but become visible next frame.
                        this._coordMapComplete = false;
                        const torusColor = perBondDashed || dashedColor || C1;
                        this.drawAromaticRingTorus(atom, atom2, torusGeo, bondR, torusColor);
                    }
                }
                else if (renderBondOrder > 1) {
                    // Reject even tiny side offsets that solveT's numerical tolerance may accept.
                    this._coordMapComplete = false;
                    //multi bond caps
                    var mfromCap = 0;
                    var mtoCap = 0;

                    if (bondR != atomBondR) {
                        //assume jmol style multiple bonds - the radius doesn't fit within atom sphere
                        mfromCap = 2;
                        mtoCap = 2;
                    }

                    const dir = p2.clone();
                    dir.sub(p1);

                    let r, r2, p1a, p1b, p2a, p2b;
                    const v = this.getSideBondV(atom, atom2, i);

                    // Determine dashed bond placement for fractional orders (aromatic)
                    let isDashedBondFlipped = false;
                    if (renderBondOrder % 1 !== 0) {
                        if (bstyle?.dashedBondFlip != null) {
                            isDashedBondFlipped = bstyle.dashedBondFlip;
                        } else {
                            isDashedBondFlipped = this.chooseDashedSide(atom, atom2, p1, p2, v);
                        }
                    }

                    const multiBondDrawMethod = geo.imposter ? GLModel.drawStickImposter : GLDraw.drawCylinder;

                    const drawSolidHalf = (from, to, radius, c1, c2, fc, tc) => {
                        if (c1 != c2) {
                            const m = new Vector3().addVectors(from, to).multiplyScalar(0.5);
                            multiBondDrawMethod(geo, from, m, radius, c1, fc, 0);
                            multiBondDrawMethod(geo, m, to, radius, c2, 0, tc);
                        } else {
                            multiBondDrawMethod(geo, from, to, radius, c1, fc, tc);
                        }
                    };

                    const drawDashedHalf = (from, to, radius, c1, c2, fc, tc) => {
                        const colors = (c1 != c2) ? [c1, c2] : [c1];
                        const segments = this.calculateDashes(from, to, radius, perBondDashLength, perBondGapLength, colors);
                        segments.forEach(segment => {
                            multiBondDrawMethod(geo, segment.from, segment.to, radius, segment.color || c1, fc, tc);
                        });
                    };

                    if (renderBondOrder > 1 && renderBondOrder <= 2) {
                        // Fractional double bond (aromatic, 1.5, etc)
                        r = bondR * doubleBondScale;
                        r2 = r * (renderBondOrder - 1); // dashed bond is thinner

                        v.multiplyScalar(r * 1.5);
                        p1a = p1.clone();
                        p1a.add(v);
                        p1b = p1.clone();
                        p1b.sub(v);

                        p2a = p1a.clone();
                        p2a.add(dir);
                        p2b = p1b.clone();
                        p2b.add(dir);

                        if (renderBondOrder === 2) {
                            // Integer double bond - both solid
                            drawSolidHalf(p1a, p2a, r, C1, C2, mfromCap, mtoCap);
                            drawSolidHalf(p1b, p2b, r, C1, C2, mfromCap, mtoCap);
                        } else {
                            // Fractional double bond (1.x) - one solid, one dashed
                            if (!isDashedBondFlipped) {
                                drawSolidHalf(p1a, p2a, r, solid1, solid2, mfromCap, mtoCap);
                                drawDashedHalf(p1b, p2b, r2, dashed1, dashed2, mfromCap, mtoCap);
                            } else {
                                drawDashedHalf(p1a, p2a, r2, dashed1, dashed2, mfromCap, mtoCap);
                                drawSolidHalf(p1b, p2b, r, solid1, solid2, mfromCap, mtoCap);
                            }
                        }

                        atomneedsi = atom.clickable || atom.hoverable;
                        atom2needsi = atom2.clickable || atom2.hoverable;

                        if (atomneedsi || atom2needsi) {
                            // Offset double-bond cylinders cannot be expressed as lerp(a1, a2, t).
                            this._pickMapComplete = false;
                            if (!mp) mp = new Vector3().addVectors(p1a, p2a)
                                .multiplyScalar(0.5);
                            if (!mp2) mp2 = new Vector3().addVectors(p1b, p2b)
                                .multiplyScalar(0.5);

                            // Account for flip - dashed bond has radius r2
                            const raRadius = (renderBondOrder === 2) ? r : (isDashedBondFlipped ? r2 : r);
                            const rbRadius = (renderBondOrder === 2) ? r : (isDashedBondFlipped ? r : r2);

                            if (atomneedsi) {
                                cylinder1a = new Cylinder(p1a, mp, raRadius);
                                cylinder1b = new Cylinder(p1b, mp2, rbRadius);
                                atom.intersectionShape.cylinder.push(cylinder1a);
                                atom.intersectionShape.cylinder.push(cylinder1b);
                            }
                            if (atom2needsi) {
                                cylinder2a = new Cylinder(p2a, mp, raRadius);
                                cylinder2b = new Cylinder(p2b, mp2, rbRadius);
                                atom2.intersectionShape.cylinder.push(cylinder2a);
                                atom2.intersectionShape.cylinder.push(cylinder2b);
                            }
                        }
                    }
                    else if (renderBondOrder > 2 && renderBondOrder <= 3) {
                        r = bondR * tripleBondScale;
                        const r3 = r * (renderBondOrder - 2); // dashed bond thinner for fractional
                        v.cross(dir);
                        v.normalize();
                        v.multiplyScalar(r * 3);

                        p1a = p1.clone();
                        p1a.add(v);
                        p1b = p1.clone();
                        p1b.sub(v);

                        p2a = p1a.clone();
                        p2a.add(dir);
                        p2b = p1b.clone();
                        p2b.add(dir);

                        if (renderBondOrder === 3) {
                            // Integer triple bond - all solid
                            drawSolidHalf(p1a, p2a, r, C1, C2, mfromCap, mtoCap);
                            drawSolidHalf(p1, p2, r, C1, C2, fromCap, toCap);
                            drawSolidHalf(p1b, p2b, r, C1, C2, mfromCap, mtoCap);
                        } else {
                            // Fractional triple bond (2.x) - one dashed
                            if (!isDashedBondFlipped) {
                                drawSolidHalf(p1a, p2a, r, solid1, solid2, mfromCap, mtoCap);
                                drawSolidHalf(p1, p2, r, solid1, solid2, fromCap, toCap);
                                drawDashedHalf(p1b, p2b, r3, dashed1, dashed2, mfromCap, mtoCap);
                            } else {
                                drawDashedHalf(p1a, p2a, r3, dashed1, dashed2, mfromCap, mtoCap);
                                drawSolidHalf(p1, p2, r, solid1, solid2, fromCap, toCap);
                                drawSolidHalf(p1b, p2b, r, solid1, solid2, mfromCap, mtoCap);
                            }
                        }

                        atomneedsi = atom.clickable || atom.hoverable;
                        atom2needsi = atom2.clickable || atom2.hoverable;

                        if (atomneedsi || atom2needsi) {
                            // Offset triple-bond cylinders cannot be expressed as lerp(a1, a2, t).
                            this._pickMapComplete = false;
                            if (!mp) mp = new Vector3().addVectors(p1a, p2a)
                                .multiplyScalar(0.5);
                            if (!mp2) mp2 = new Vector3().addVectors(p1b, p2b)
                                .multiplyScalar(0.5);
                            if (!mp3) mp3 = new Vector3().addVectors(p1, p2)
                                .multiplyScalar(0.5);

                            // Account for flip - dashed bond has radius r3
                            const raRadius = (renderBondOrder === 3) ? r : (isDashedBondFlipped ? r3 : r);
                            const rbRadius = (renderBondOrder === 3) ? r : (isDashedBondFlipped ? r : r3);

                            if (atomneedsi) {
                                cylinder1a = new Cylinder(p1a.clone(), mp.clone(), raRadius);
                                cylinder1b = new Cylinder(p1b.clone(), mp2.clone(), rbRadius);
                                cylinder1c = new Cylinder(p1.clone(), mp3.clone(), r);
                                atom.intersectionShape.cylinder.push(cylinder1a);
                                atom.intersectionShape.cylinder.push(cylinder1b);
                                atom.intersectionShape.cylinder.push(cylinder1c);
                            }
                            if (atom2needsi) {
                                cylinder2a = new Cylinder(p2a.clone(), mp.clone(), raRadius);
                                cylinder2b = new Cylinder(p2b.clone(), mp2.clone(), rbRadius);
                                cylinder2c = new Cylinder(p2.clone(), mp3.clone(), r);
                                atom2.intersectionShape.cylinder.push(cylinder2a);
                                atom2.intersectionShape.cylinder.push(cylinder2b);
                                atom2.intersectionShape.cylinder.push(cylinder2c);
                            }
                        }
                    }
                }

            }

        }

        // draw non bonded heteroatoms as spheres
        var drawSphere = false;
        var numsinglebonds = 0;
        var differentradii = false;
        let insetCoversJoint = false;
        //also, if any bonds were drawn as multiples, need sphere
        for (i = 0; i < atom.bonds.length; i++) {
            singleBond = atomSingleBond;
            var bstyle = atom.bondStyles?.[i];
            if (bstyle) {
                if (bstyle.singleBond) singleBond = true;
                if (bstyle.radius && bstyle.radius != atomBondR) {
                    differentradii = true;
                }
            }
            if (singleBond || atom.bondOrder[i] == 1) {
                numsinglebonds++;
            }
            // The lower-index endpoint supplies the style actually used to draw
            // this bond. Hidden, wire-only, dashed, or thinner bonds do not cover
            // the whole joint and may still need its sphere.
            const neighbor = atoms[atom.bonds[i]];
            const owner = atom.index < neighbor.index ? atom : neighbor;
            const ownerStyle = owner.style.stick;
            const bondIndex = owner === atom ? i : owner.bonds.indexOf(atom.index);
            const bondStyle = owner.bondStyles?.[bondIndex];
            const radius = bondStyle?.radius || ownerStyle?.radius || this.defaultStickRadius;
            if (neighbor.style.stick && !neighbor.style.stick.hidden
                && ownerStyle.aromaticStyle === "inset" && !ownerStyle.dashedBonds
                && owner.bondOrder[bondIndex] === 4 && !bondStyle?.iswire && radius >= atomBondR
                && (geo.imposter || (!atom.capDrawn && atom.bonds.length < 4))) {
                insetCoversJoint = true;
            }
        }

        if (differentradii) { //jmol style double/triple bonds - no sphere
            if (numsinglebonds > 0) drawSphere = true; //unless needed as a cap
        }
        else if (numsinglebonds == 0 && (atom.bonds.length > 0 || style.showNonBonded)) {
            drawSphere = true;
        }

        // Inset bonds already meet at the atom centers with full-radius rounded
        // ends, so a separate junction sphere is redundant (and darkens opacity).
        if (drawSphere && !insetCoversJoint) {
            bondR = atomBondR;
            //do not use bond style as this can be variable, particularly
            //with jmol export of double/triple bonds
            if (geo.imposter) {
                // Per-atom stick opacity: a translucent atom's cap goes to the stick twin's caps,
                // carrying its opacity, like its half-sticks.
                const capAlpha = (style.opacity !== undefined) ? parseFloat(style.opacity as any) : 1.0;
                const capGeo = (capAlpha < 1.0 && this._transStickGeo) ? this._transStickGeo.sphereGeometry : geo.sphereGeometry;
                const cap = this.drawSphereImposter(capGeo, atom as XYZ, bondR, atomColor, capAlpha);
                // Joint caps sit on the atom centre, same degenerate span as a plain sphere.
                // Without this they would stay put while the cylinders moved, leaving gaps at
                // every bond junction during an animation.
                this.recordSpan(capGeo, cap.geoGroup, GLModel.ARR_VERTEX, cap.startv, 4, atom, atom, 0);
                if (capGeo.alpha) this.recordStickAlpha(capGeo, cap.geoGroup, cap.startv, atom, false);
            }
            else {
                GLDraw.drawSphere(geo, atom, bondR, atomColor);
            }
        }

        GLModel._bondCtx = null;   // never let a bond pair outlive the bond that set it
    };



    /** Clear picking geometry before rebuilding a frame. */
    private resetIntersectionShapes(atoms: AtomSpec[]): void {
        for (const atom of atoms) {
            if (atom && (atom.clickable || atom.hoverable)) {
                atom.intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
            }
        }
    }

    // go through all the atoms and regenerate their geometries
    // we try to have one geometry for each style since this is much much
    // faster
    // at some point we should optimize this to avoid unnecessary
    // recalculation
    /** param {AtomSpec[]} atoms */
    private createMolObj(atoms: AtomSpec[], options?) {

        options = options || {};

        this._drawnAromaticRings = new Set();
        this._ringCache = new Map();
        this._transSphereGeo = null;
        this._transStickGeo = null;
        this._coordMap = [];
        this._coordMapComplete = true;
        this._pickMap = [];
        this._pickMapComplete = true;
        this._pickShapes = new Array(atoms.length).fill(null);
        this._sphereRadiusMap = [];
        this._sphereAlphaMap = [];
        this._stickAlphaMap = [];
        this._coordIndex = new Map();
        for (let ai = 0; ai < atoms.length; ai++) this._coordIndex.set(atoms[ai], ai);
        this._coordAtomCount = atoms.length;

        // Picking shapes are stored on atoms, so clear stale frame geometry before rebuilding.
        this.resetIntersectionShapes(atoms);
        for (let ai = 0; ai < atoms.length; ai++) {
            if (atoms[ai] && (atoms[ai].clickable || atoms[ai].hoverable)) {
                this._pickShapes[ai] = atoms[ai].intersectionShape;
            }
        }

        var ret = new Object3D();
        var cartoonAtoms = [];
        var lineGeometries: Record<number, Geometry> = {};
        var crossGeometries: Record<number, Geometry> = {};

        var drawSphereFunc = this.drawAtomSphere;
        var sphereGeometry: Geometry = null;
        var stickGeometry: Geometry = null;
        var torusGeometry: Geometry = null;

        // Per-atom sphere opacity (issue #166) is only meaningful when sphere-styled atoms
        // actually DISAGREE about opacity -- that is the case the consensus scan below warns
        // about ("opacity is ambiguous") and then resolves by clamping every sphere to opaque,
        // discarding the translucency the caller asked for. A model whose spheres share one
        // value has always rendered correctly through the material, so it must keep doing so:
        // opacity is a pre-existing whole-model style, and a uniform value is indistinguishable
        // from that legacy usage. Deciding here, before any geometry exists, is what lets the
        // draw loop below stay single-pass.
        var sphereOpacityVaries = false;
        let seenSphereOpacity: number | null = null;
        for (let a = 0, na = atoms.length; a < na; a++) {
            const sstyle = atoms[a]?.style?.sphere;
            if (!sstyle || sstyle.hidden) continue;
            const o = (sstyle.opacity !== undefined) ? parseFloat(sstyle.opacity as any) : 1.0;
            if (seenSphereOpacity === null) seenSphereOpacity = o;
            else if (o !== seenSphereOpacity) { sphereOpacityVaries = true; break; }
        }
        // Whether per-atom alpha is in play, i.e. whether the translucent twin is built: either the
        // spheres disagree (above), or the caller opted in with setOpacityAnimated() because it
        // will change opacities in place later, which needs per-vertex alpha even when every
        // translucent sphere starts at the same value.
        const perAtomAlpha = sphereOpacityVaries ||
            (this._opacityAnimated && seenSphereOpacity !== null && seenSphereOpacity < 1.0);
        // The same decision for sticks, i.e. whether the stick twin is built (see _transStickGeo):
        // stick opacities disagree, or the caller opted in.
        var stickOpacityVaries = false;
        let seenStickOpacity: number | null = null;
        for (let a = 0, na = atoms.length; a < na; a++) {
            const kstyle = atoms[a]?.style?.stick;
            if (!kstyle || kstyle.hidden) continue;
            const o = (kstyle.opacity !== undefined) ? parseFloat(kstyle.opacity as any) : 1.0;
            if (seenStickOpacity === null) seenStickOpacity = o;
            else if (o !== seenStickOpacity) { stickOpacityVaries = true; break; }
        }
        const perAtomStickAlpha = stickOpacityVaries ||
            (this._opacityAnimated && seenStickOpacity !== null && seenStickOpacity < 1.0);

        if (options.supportsImposters) {
            // Each sphere, translucent sphere or joint-cap geometry emits at most one quad per atom.
            const sphereVertexCapacity = atoms.length * 4;
            torusGeometry = new Geometry(true);
            torusGeometry.imposter = true;
            torusGeometry.radii = true; // radiusArray encodes outerR + billboard corner
            drawSphereFunc = this.drawAtomImposter;
            sphereGeometry = new Geometry(true, false, false, false, sphereVertexCapacity);
            sphereGeometry.imposter = true;
            // Per-atom opacity (issue #166): translucent atoms get their OWN geometry so the
            // opaque ones stay in the opaque pass (see _transSphereGeo). Only this twin
            // allocates alphaArray; drawAtomImposter reroutes atoms with opacity < 1 into it.
            // Built ONLY when opacities disagree (or setOpacityAnimated() opted in): left null,
            // the reroute in drawAtomImposter cannot fire, every sphere lands in sphereGeometry,
            // and the whole feature is inert -- which is what keeps uniform-opacity models on
            // their legacy path.
            if (perAtomAlpha) {
                this._transSphereGeo = new Geometry(true, false, false, false, sphereVertexCapacity);
                this._transSphereGeo.imposter = true;
                this._transSphereGeo.alpha = true;
            }
            stickGeometry = new Geometry(true, true);
            stickGeometry.imposter = true;
            stickGeometry.sphereGeometry = new Geometry(true, false, false, false, sphereVertexCapacity); //for caps
            stickGeometry.sphereGeometry.imposter = true;
            stickGeometry.drawnCaps = {};
            // Per-atom stick opacity: the stick twin and its caps, both carrying per-vertex alpha.
            // Built ONLY when stick opacities disagree (or setOpacityAnimated() opted in), so
            // uniform-opacity sticks keep their legacy path.
            if (perAtomStickAlpha) {
                this._transStickGeo = new Geometry(true, true, false, true);
                this._transStickGeo.imposter = true;
                this._transStickGeo.sphereGeometry = new Geometry(true, false, false, true, sphereVertexCapacity);
                this._transStickGeo.sphereGeometry.imposter = true;
            }
        }
        else if (options.supportsAIA) {
            torusGeometry = new Geometry(true);
            drawSphereFunc = this.drawAtomInstanced;
            sphereGeometry = new Geometry(false, true, true);
            sphereGeometry.instanced = true;
            stickGeometry = new Geometry(true); //don't actually have instanced sticks
        } else {
            torusGeometry = new Geometry(true);
            sphereGeometry = new Geometry(true);
            stickGeometry = new Geometry(true);
        }

        var i, j, n, testOpacities;
        var opacities: any = {};
        var range = [Number.POSITIVE_INFINITY, Number.NEGATIVE_INFINITY];
        for (i = 0, n = atoms.length; i < n; i++) {
            var atom = atoms[i];
            // recreate gl info for each atom as necessary
            // set up appropriate intersection spheres for clickable atoms

            if (atom && atom.style) {

                // These representations have no coordinate recipes. Check requested styles,
                // since a degenerate conformation may not emit their geometry until later.
                const style = atom.style;
                if ((style.cross && !style.cross.hidden) ||
                    (style.cartoon && !style.cartoon.hidden) ||
                    (!options.supportsImposters && ((style.sphere && !style.sphere.hidden) ||
                        (style.stick && !style.stick.hidden)))) {
                    this._coordMapComplete = false;
                }
                if ((atom.clickable || atom.hoverable) &&
                    ((style.cross && !style.cross.hidden) || (style.cartoon && !style.cartoon.hidden))) {
                    this._pickMapComplete = false;
                }

                if ((atom.clickable || atom.hoverable) && atom.intersectionShape === undefined)
                    atom.intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };

                // PER-ATOM SPHERE OPACITY (issue #166): sphere stays in this scan unconditionally.
                // When opacities agree it is what sets sphereMaterial.opacity below, i.e. the
                // legacy whole-model path. When they DISAGREE the scan's own ambiguity branch
                // clamps opacities.sphere to 1, which is exactly right now: the translucent
                // atoms have been rerouted to _transSphereGeo and carry their opacity per-vertex,
                // so what remains in sphereGeometry is the opaque subset.
                testOpacities = { line: undefined, cross: undefined, stick: undefined, sphere: undefined };
                for (j in testOpacities) {
                    if (atom.style[j]) {
                        if (atom.style[j].opacity !== undefined)
                            testOpacities[j] = parseFloat(atom.style[j].opacity);
                        else
                            testOpacities[j] = 1;

                    } else testOpacities[j] = undefined;

                    if (opacities[j] !== undefined) {
                        if (testOpacities[j] != undefined && opacities[j] != testOpacities[j]) {
                            // Disagreeing SPHERE opacities are no longer an ambiguity (issue
                            // #166) -- those atoms render per-vertex out of _transSphereGeo, so
                            // the warning would fire on correct usage. Nor are disagreeing STICK
                            // opacities, which render out of _transStickGeo. The clamp still
                            // stands: it is what leaves the remaining opaque subset opaque.
                            if (!(j === 'sphere' && sphereOpacityVaries) && !(j === 'stick' && stickOpacityVaries))
                                console.log("Warning: " + j + " opacity is ambiguous");
                            opacities[j] = 1;
                        }

                    } else opacities[j] = testOpacities[j];
                }

                drawSphereFunc.call(this, atom, sphereGeometry);
                this.drawAtomClickSphere(atom);
                this.drawAtomCross(atom, crossGeometries);
                this.drawBondLines(atom, atoms, lineGeometries);
                this.drawBondSticks(atom, atoms, stickGeometry, torusGeometry);

                if (typeof (atom.style.cartoon) !== "undefined" && !atom.style.cartoon.hidden) {
                    //gradient color scheme range
                    if (atom.style.cartoon.color === "spectrum" && typeof (atom.resi) === "number" && !atom.hetflag) {
                        if (atom.resi < range[0])
                            range[0] = atom.resi;
                        if (atom.resi > range[1])
                            range[1] = atom.resi;
                    }

                    cartoonAtoms.push(atom);
                }
            }
        }
        // create cartoon if needed - this is a whole model analysis
        if (cartoonAtoms.length > 0) {
            drawCartoon(ret, cartoonAtoms, range, this.defaultCartoonQuality);
        }

        // add sphere geometry
        if (sphereGeometry && sphereGeometry.vertices > 0) {
            //Initialize buffers in geometry
            sphereGeometry.initTypedArrays();
            var sphereMaterial = null;
            var sphere = null;

            //create appropriate material
            if (sphereGeometry.imposter) {
                sphereMaterial = new SphereImposterMaterial({
                    ambient: 0x000000,
                    vertexColors: true,
                    reflectivity: 0
                });
            }
            else if (sphereGeometry.instanced) {
                sphere = new Geometry(true);
                GLDraw.drawSphere(sphere, { x: 0, y: 0, z: 0 }, 1, new Color(0.5, 0.5, 0.5));
                sphere.initTypedArrays();
                sphereMaterial = new InstancedMaterial({
                    sphereMaterial: new MeshLambertMaterial({
                        ambient: 0x000000,
                        vertexColors: true,
                        reflectivity: 0,
                    }),
                    sphere: sphere
                });
            }
            else { //regular mesh
                sphereMaterial = new MeshLambertMaterial({
                    ambient: 0x000000,
                    vertexColors: true,
                    reflectivity: 0,
                });
            }
            if (opacities.sphere < 1 && opacities.sphere >= 0) {
                // Legacy whole-model opacity (non-imposter paths; on the imposter path,
                // per-atom opacity rides the translucent twin below instead).
                sphereMaterial.transparent = true;
                sphereMaterial.opacity = opacities.sphere;
            }

            sphere = new Mesh(sphereGeometry, sphereMaterial);
            ret.add(sphere);
        }

        // The stick twin (per-atom stick opacity): translucent half-sticks, then their joint caps,
        // each in its own mesh, added BEFORE the translucent spheres. The transparent pass draws
        // a model's meshes in the order they were added, and nothing sorts a stick against a
        // sphere: drawn first, a bond is blended under its see-through atoms and reads as lying
        // inside them rather than drawn over them. The vertices carry the opacity, so
        // material.opacity stays 1.
        //
        // Like the sphere twin, they write no depth and are sorted back to front, so a stick
        // shows through the stick in front of it. A bond's two halves never overlap (the cut
        // end, see drawStickImposter). At an atom the rounded ends of its sticks do, and blend
        // into a joint a little denser than the sticks, at the atom's own opacity.
        var stickTwin = this._transStickGeo;
        this._transStickGeo = null;
        if (stickTwin && stickTwin.vertices > 0) {
            stickTwin.initTypedArrays();
            var stickMaterialTrans: any = new StickImposterMaterial({
                ambient: 0x000000,
                vertexColors: true,
                reflectivity: 0
            });
            stickMaterialTrans.transparent = true;
            stickMaterialTrans.depthWrite = false;
            ret.add(new Mesh(stickTwin, stickMaterialTrans));
        }
        if (stickTwin && stickTwin.sphereGeometry.vertices > 0) {
            stickTwin.sphereGeometry.initTypedArrays();
            var capMaterialTrans: any = new SphereImposterMaterial({
                ambient: 0x000000,
                vertexColors: true,
                reflectivity: 0
            });
            capMaterialTrans.transparent = true;
            capMaterialTrans.depthWrite = false;
            ret.add(new Mesh(stickTwin.sphereGeometry, capMaterialTrans));
        }

        // Translucent sphere imposters (per-atom opacity, issue #166): their own mesh, so
        // ghosts blend over the opaque atoms behind them instead of depth-suppressing them.
        // The vertices carry the opacity values; material.opacity stays 1 -- setting it
        // would double-fade every atom.
        if (this._transSphereGeo && this._transSphereGeo.vertices > 0) {
            this._transSphereGeo.initTypedArrays();
            var sphereMaterialTrans: any = new SphereImposterMaterial({
                ambient: 0x000000,
                vertexColors: true,
                reflectivity: 0
            });
            sphereMaterialTrans.transparent = true;
            // No depth WRITES from ghosts: the renderer's back-to-front quad sort owns
            // ghost-vs-ghost order now (sortAlphaQuads), and a near ghost stamping the depth
            // buffer would discard the far ghosts behind it -- the exact single-layer clamp
            // the sorted path exists to remove. Depth TEST stays on, so opaque geometry in
            // front still occludes ghosts correctly.
            sphereMaterialTrans.depthWrite = false;
            ret.add(new Mesh(this._transSphereGeo, sphereMaterialTrans));
        }
        this._transSphereGeo = null;

        // add stick geometry
        if (stickGeometry.vertices > 0) {

            var stickMaterial = null;
            var ballMaterial = null;
            var balls = stickGeometry.sphereGeometry;
            if (!balls || typeof (balls.vertices) === 'undefined' || balls.vertices == 0) balls = null; //no balls

            //Initialize buffers in geometry
            stickGeometry.initTypedArrays();
            if (balls) balls.initTypedArrays();

            //create material
            var matvals = { ambient: 0x000000, vertexColors: true, reflectivity: 0 };

            if (stickGeometry.imposter) {
                stickMaterial = new StickImposterMaterial(matvals);
                ballMaterial = new SphereImposterMaterial(matvals);
            } else {
                stickMaterial = new MeshLambertMaterial(matvals);
                ballMaterial = new MeshLambertMaterial(matvals);

                if (stickMaterial.wireframe) {
                    stickGeometry.setUpWireframe();
                    if (balls) balls.setUpWireframe();
                }
            }

            if (opacities.stick < 1 && opacities.stick >= 0) {
                stickMaterial.transparent = true;
                stickMaterial.opacity = opacities.stick;
                ballMaterial.transparent = true;
                ballMaterial.opacity = opacities.stick;
            }
            var sticks = new Mesh(stickGeometry, stickMaterial);
            ret.add(sticks);

            if (balls) {
                var stickspheres = new Mesh(balls, ballMaterial);
                ret.add(stickspheres);
            }
        }
        else if (stickTwin && stickGeometry.sphereGeometry.vertices > 0) {
            // Every half-stick went to the stick twin, but opaque atoms can still have joint caps.
            stickGeometry.sphereGeometry.initTypedArrays();
            ret.add(new Mesh(stickGeometry.sphereGeometry, new SphereImposterMaterial({
                ambient: 0x000000,
                vertexColors: true,
                reflectivity: 0
            })));
        }

        if (torusGeometry.vertices > 0) {
            torusGeometry.initTypedArrays();
            var torusMaterial: any;
            if (torusGeometry.imposter) {
                torusMaterial = new RingImposterMaterial({
                    ambient: 0x000000,
                    vertexColors: true,
                    reflectivity: 0
                });
            } else {
                torusMaterial = new MeshLambertMaterial({
                    ambient: 0x000000,
                    vertexColors: true,
                    reflectivity: 0
                });
            }
            if (opacities.stick < 1 && opacities.stick >= 0) {
                torusMaterial.transparent = true;
                torusMaterial.opacity = opacities.stick;
            }
            ret.add(new Mesh(torusGeometry, torusMaterial as Material));
        }

        //var linewidth;
        // add any line geometries, distinguished by line width
        var linewidth;
        for (i in lineGeometries) {
            if (lineGeometries.hasOwnProperty(i)) {
                linewidth = i;
                var lineMaterial = new LineBasicMaterial({
                    linewidth: linewidth,
                    vertexColors: true
                });
                if (opacities.line < 1 && opacities.line >= 0) {
                    lineMaterial.transparent = true;
                    lineMaterial.opacity = opacities.line;
                }

                lineGeometries[i].initTypedArrays();

                var line = new Line(lineGeometries[i], lineMaterial as Material, LineStyle.LinePieces);

                ret.add(line);
            }
        }

        // add any cross geometries
        for (i in crossGeometries) {
            if (crossGeometries.hasOwnProperty(i)) {
                linewidth = i;
                var crossMaterial = new LineBasicMaterial({
                    linewidth: linewidth,
                    vertexColors: true
                });
                if (opacities.cross < 1 && opacities.cross >= 0) {
                    crossMaterial.transparent = true;
                    crossMaterial.opacity = opacities.cross;
                }

                crossGeometries[i].initTypedArrays();

                var cross = new Line(crossGeometries[i], crossMaterial as Material, LineStyle.LinePieces);

                ret.add(cross);
            }
        }


        //for BIOMT assembly
        if (this.dontDuplicateAtoms && this.modelData.symmetries && this.modelData.symmetries.length > 0) {
            var finalRet = new Object3D();
            var t;
            for (t = 0; t < this.modelData.symmetries.length; t++) {
                var transformedRet = new Object3D();
                transformedRet = ret.clone();
                transformedRet.matrix.copy(this.modelData.symmetries[t]);
                transformedRet.matrixAutoUpdate = false;
                finalRet.add(transformedRet);
            }
            return finalRet;
        }

        return ret;
    };

    /**
     * Return the viewer associated with this model, if one was provided.
     * @returns {GLViewer|undefined}
     */
    public getViewer() {
        return this.viewer;
    }

    /**
     * Return atom, frame and metadata references suitable for setInternalState,
     * together with model visibility and symmetry settings. This is not a deep
     * copy: editing the returned arrays also edits the model. Use the viewer's
     * getInternalState for a detached, JSON-safe scene snapshot.
     *
    */
    public getInternalState() {
        return {
            'atoms': this.atoms,
            'frames': this.frames,
            'modelData': this.modelData,
            'modelDatas': this.modelDatas,
            'hidden': this.hidden,
            'dontDuplicateAtoms': this.dontDuplicateAtoms,
            // JSON cannot retain custom properties on the frames array. A remote
            // snapshot carries its timeline but only the supplied coordinates;
            // recipients must not independently fetch remote trajectory frames.
            ...(this.frames.url !== undefined || this.frames.snapshot
                ? { snapshotFrameCount: this.getNumFrames() } : {})
        };
    };

    /**
     * Overwrite the internal model state with the passed state.
     *
    */
    public setInternalState(state) {
        this.frameRequest++;
        this.atoms = state.atoms;
        this.frames = state.frames || [];
        if (Number.isSafeInteger(state.snapshotFrameCount) && state.snapshotFrameCount >= 0 && this.frames.url === undefined) {
            this.frames.numFrames = state.snapshotFrameCount;
            this.frames.snapshot = true;
        }
        if (state.modelData !== undefined) this.modelData = state.modelData;
        if (state.modelDatas !== undefined) this.modelDatas = state.modelDatas;
        if (state.hidden !== undefined) this.hidden = state.hidden;
        if (state.dontDuplicateAtoms !== undefined) this.dontDuplicateAtoms = state.dontDuplicateAtoms;
        this.molObj = null;
    };

    /**
     * Return the crystallographic metadata object, or null when none is available.
     * A fractional-to-Cartesian matrix is computed from cell parameters if missing.
     * The returned object is a live reference, not a copy.
     *
     *
     */
    public getCrystData() {
        if (this.modelData.cryst) {
            // add the matrix if it is missing
            if (!this.modelData.cryst.matrix) {
                const cryst = this.modelData.cryst;
                this.modelData.cryst.matrix = conversionMatrix3(
                    cryst.a, cryst.b, cryst.c,
                    cryst.alpha, cryst.beta, cryst.gamma
                );
            }
            return this.modelData.cryst;
        } else {
            return null;
        }
    };

    /**
     * Set crystallographic information using three angles and three lengths
     *
     * @param {number} [a=1] - Unit cell side length in angstroms.
     * @param {number} [b=1] - Unit cell side length in angstroms.
     * @param {number} [c=1] - Unit cell side length in angstroms.
     * @param {number} alpha - unit cell angle in degrees (default 90)
     * @param {number} beta - unit cell angle in degrees (default 90)
     * @param {number} gamma - unit cell angle in degrees (default 90)

     */
    public setCrystData(a?: number, b?: number, c?: number, alpha?: number, beta?: number, gamma?: number) {
        //I am assuming these
        a = a || 1.0;
        b = b || 1.0;
        c = c || 1.0;
        alpha = alpha || 90;
        beta = beta || 90;
        gamma = gamma || 90;

        const matrix = conversionMatrix3(a, b, c, alpha, beta, gamma);
        this.modelData.cryst = {
            'a': a, 'b': b, 'c': c,
            'alpha': alpha, 'beta': beta, 'gamma': gamma,
            'matrix': matrix
        };
    };

    /**
     * Set the crystallographic matrix to the given matrix.
     *
     * This function removes `a`, `b`, `c`, `alpha`, `beta`, `gamma` from
     * the crystal data.
     *
     * @param {Matrix3} matrix - unit cell matrix
     */
    public setCrystMatrix(matrix: Matrix3) {
        matrix = matrix || new Matrix3(
            1, 0, 0,
            0, 1, 0,
            0, 0, 1
        );

        this.modelData.cryst = {
            'matrix': matrix
        };
    };

    /**
     * Returns list of rotational/translational matrices if there is BIOMT data
     * Otherwise returns a list containing the identity matrix
     *
     * @return {Array<Matrix4>}
     *
     */
    public getSymmetries() {

        if (typeof (this.modelData.symmetries) == 'undefined') {
            this.modelData.symmetries = [this.idMatrix];
        }
        return this.modelData.symmetries;
    };

    /**
     * Sets symmetries based on specified matrices in list
     *
     * @param {Array<Matrix4>} list
     *
     */
    public setSymmetries(list) {
        if (typeof (list) == "undefined") { //delete sym data
            this.modelData.symmetries = [this.idMatrix];
        }
        else {
            this.modelData.symmetries = list;
            this.molObj = null;
        }
    };

    /**
     * Returns model id number
     *
     * @return {number} Model ID
     */
    public getID() {
        return this.id;
    };

    /**
     * Returns the number of frames in the model.
     *
     * @return {number}
     */
    public getNumFrames(): number {
        return (this.frames.numFrames != undefined) ? this.frames.numFrames : this.frames.length;
    };

    private adjustCoord(x1: number, x2: number, margin: number, adjust: number) {
        //return new value of x2 that isn't more than margin away
        var dist = x2 - x1;
        if (dist < -margin) {
            return x2 + adjust;
        } else if (dist > margin) {
            return x2 - adjust;
        }
        return x2;
    };
    //go over current atoms in depth first order and ensure that connected
    //attoms aren't split across the box
    private adjustCoordinatesToBox() {
        if (!this.box) return;
        if (!this.atomdfs) return;
        var bx = this.box[0];
        var by = this.box[1];
        var bz = this.box[2];
        var mx = bx * 0.9;
        var my = by * 0.9;
        var mz = bz * 0.9;

        for (var c = 0; c < this.atomdfs.length; c++) {
            //for each connected component
            var component = this.atomdfs[c];
            for (var i = 1; i < component.length; i++) {
                //compare each atom to its previous and prevent coordinates from wrapping
                var atom = this.atoms[component[i][0]];
                var prev = this.atoms[component[i][1]];
                atom.x = this.adjustCoord(prev.x, atom.x, mx, bx);
                atom.y = this.adjustCoord(prev.y, atom.y, my, by);
                atom.z = this.adjustCoord(prev.z, atom.z, mz, bz);
            }
        }
    };

    /**
     * Sets model's atomlist to the specified frame. Indices wrap modulo the
     * frame count, so -1 selects the last frame and -2 the second to last.
     * Fractional indices truncate toward zero; non-finite values use frame zero.
     * Only the latest requested remote frame is applied. Superseded responses are
     * ignored and their promises resolve, including when those downloads fail.
     *
     * @param {number} framenum - model's atoms are set to this index in frames list
     * @param {Object} options - {fast: true} replays the frame's coordinates into the existing
     *   geometry via syncAtomPositions() instead of rebuilding it; falls back to a rebuild when
     *   the replay cannot apply. Off by default. Without fast, even the current frame is
     *   rebuilt to reflect direct atom edits and changes to external color-function state.
     * @return {Promise}
     */
    public setFrame(framenum: number, options: { fast?: boolean } = {}) {
        var numFrames = this.getNumFrames();
        let model = this;
        let viewer = this.viewer;
        // options.fast: when only coordinates change between frames, replay them into the
        // existing geometry (syncAtomPositions) instead of discarding it for a full rebuild.
        // Falls back to the rebuild whenever the replay refuses (nothing built yet, a
        // representation it cannot express, a different atom count). Off by default: it holds
        // bond topology fixed across frames, which is right for a trajectory but is a change
        // from re-deriving bonds every frame, so callers opt in.
        return new Promise<void>(function (resolve, reject) {
            if (numFrames == 0) {
                resolve();
                return;
            }
            const request = ++model.frameRequest;
            const requested = Number.isFinite(framenum) ? Math.trunc(framenum) : 0;
            framenum = ((requested % numFrames) + numFrames) % numFrames;
            if (model.frames.snapshot) {
                // Follow the instructor's timeline while displaying the latest
                // delivered coordinates, including frame-specific overlays.
                if (!options.fast || !model.syncAtomPositions()) model.molObj = null;
                resolve();
                return;
            }
            if (model.frames.url != undefined) {
                const frames = model.frames;
                const atoms = model.atoms;
                const atomCount = atoms.length;
                const atomIndexMap: number[] | undefined = frames.atomIndexMap;
                const isCurrent = () => request === model.frameRequest && model.frames === frames &&
                    model.atoms === atoms && atoms.length === atomCount;
                var url = frames.url;
                getbin(url + "/traj/frame/" + framenum + "/" + frames.path, undefined, 'POST', undefined).then(function (buffer) {
                    if (!isCurrent()) {
                        resolve();
                        return;
                    }
                    var values = new Float32Array(buffer, 44);
                    var count = 0;
                    for (var i = 0; i < atomCount; i++) {
                        if (atomIndexMap) count = 3 * atomIndexMap[i];
                        atoms[i].x = values[count++];
                        atoms[i].y = values[count++];
                        atoms[i].z = values[count++];
                    }
                    //if a box was provided, check to see if we need to wrap connected components
                    if (model.box && model.atomdfs) {
                        model.adjustCoordinatesToBox();
                    }
                    // Commit geometry changes after loading; rendering may have occurred while waiting.
                    if (!options.fast || !model.syncAtomPositions()) model.molObj = null;
                    resolve();
                }).catch(function (error) {
                    if (isCurrent()) reject(error);
                    else resolve();
                });
            }
            else {
                model.atoms = model.frames[framenum];
                // A single frame can still have direct atom edits or dynamic colors.
                if (!options.fast || !model.syncAtomPositions()) model.molObj = null;
                resolve();
            }
            if (model.modelDatas && framenum < model.modelDatas.length) {
                model.modelData = model.modelDatas[framenum] || {};
                if (model.unitCellObjects && viewer) {
                    viewer.removeUnitCell(model);
                    viewer.addUnitCell(model);
                }
            }
        });
    };

    /**
     * Append one atom array by reference as a frame. This does not switch frames or
     * infer bonds; provide initialized atoms and call setFrame to select it.
     *
     * @param {AtomSpec[]} atoms - atoms comprising the new frame
     */
    public addFrame(atoms: AtomSpec[]) {
        this.frames.push(atoms);
    };


    /**
     * If model atoms have dx, dy, dz properties (in some xyz files), vibrate generates trajectory frames from those displacements.
     * Model can then be animated
     *
     * @param {number} numFrames - number of frames to be created, default to 10
     * @param {number} amplitude - amplitude of distortion, default to 1 (full)
     * @param {boolean} bothWays - if true, extend both in positive and negative directions by numFrames
     * @param {ArrowSpec} arrowSpec - specification for drawing animated arrows. If color isn't specified, atom color (sphere, stick, line preference) is used.
     *@example

      $3Dmol.download("pdb:4UAA",viewer,{},function(){
        viewer.setStyle({},{stick:{}});
        viewer.vibrate(10, 1);
        viewer.animate({loop: "forward",reps: 1});

        viewer.zoomTo();
              viewer.render();
          });
     */
    public vibrate(numFrames: number = 10, amplitude: number = 1, bothWays: boolean = false, arrowSpec?: ArrowSpec) {
        var start = 0;
        var end = numFrames;
        let viewer = this.viewer;
        if (bothWays) {
            start = -numFrames;
            end = numFrames;
        }

        //to enable multiple setting of vibrate with bothWays, must record original position
        if (this.frames !== undefined && this.frames.origIndex !== undefined) {
            this.setFrame(this.frames.origIndex);
        } else {
            this.setFrame(0);
        }

        if (start < end) this.frames = []; //clear
        if (bothWays) this.frames.origIndex = numFrames;

        for (var i = start; i < end; i++) {
            var newAtoms = [];
            var currframe = this.frames.length;
            if (i == 0 && !arrowSpec) { //still need to calculate if drawing arrows
                this.frames.push(this.atoms);
                continue;
            }
            for (var j = 0; j < this.atoms.length; j++) {
                var dx = getAtomProperty(this.atoms[j], 'dx');
                var dy = getAtomProperty(this.atoms[j], 'dy');
                var dz = getAtomProperty(this.atoms[j], 'dz');
                var newVector = new Vector3(dx, dy, dz);
                var starting = new Vector3(this.atoms[j].x, this.atoms[j].y, this.atoms[j].z);
                var mult = (i * amplitude) / numFrames;
                newVector.multiplyScalar(mult);
                starting.add(newVector);
                var newAtom: any = {};
                for (var k in this.atoms[j]) {
                    newAtom[k] = this.atoms[j][k];
                }
                newAtom.x = starting.x;
                newAtom.y = starting.y;
                newAtom.z = starting.z;
                newAtoms.push(newAtom);
                if (viewer && arrowSpec) {
                    var spec = extend({}, arrowSpec);
                    var arrowend = new Vector3(dx, dy, dz);
                    arrowend.multiplyScalar(amplitude);
                    arrowend.add(starting);

                    spec.start = starting;
                    spec.end = arrowend;
                    spec.frame = currframe;
                    if (!spec.color) {
                        var s = newAtom.style.sphere;
                        if (!s) s = newAtom.style.stick;
                        if (!s) s = newAtom.style.line;
                        spec.color = getColorFromStyle(newAtom, s);
                    }
                    viewer.addArrow(spec);
                }
            }
            this.frames.push(newAtoms);
        }
    };

    // set default style and colors for atoms
    public setAtomDefaults(atoms: AtomSpec[]) {
        for (let i = 0; i < atoms.length; i++) {
            let atom = atoms[i];
            if (atom) {
                atom.style = atom.style || deepCopy(GLModel.defaultAtomStyle);
                atom.color = atom.color ?? this.ElementColors[atom.elem] ?? this.defaultColor;
                atom.model = this.id;
                if (atom.clickable || atom.hoverable)
                    atom.intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
            }
        }
    };

    /** Load molecular data into this model. The first load initializes frames and
     * selects the first nonempty frame. Later loads append atoms to the current frame
     * unless options.frames is true. Use options.multimodel to read multiple structures.
     *
     * @param {string|ArrayBuffer|Uint8Array} data - File contents. Binary formats accept bytes; PSE also accepts base64.
     * @param {string} format - Format key or filename (e.g. 'pdb', 'sdf.gz', 'pse'); see {@link FileFormats}.
     * @param {ParserOptionsSpec} options - format dependent options. Attributes depend on the input format
     */
    public addMolData(data: string | ArrayBuffer | Uint8Array, format: string, options: ParserOptionsSpec = {}) {
        var parsedAtoms = GLModel.parseMolData(data, format, options);
        this.dontDuplicateAtoms = !options.duplicateAssemblyAtoms;
        var mData = parsedAtoms.modelData;
        if (mData) {
            if (Array.isArray(mData)) {
                this.modelData = mData[0] || {};
                this.modelDatas = mData;
            } else {
                this.modelData = mData;
            }
        }

        if (parsedAtoms.box) {
            this.box = parsedAtoms.box;
        } else {
            this.box = null;
        }

        if (this.frames.length == 0) { //first call
            // Empty PSE states have a position on the animation timeline.
            const keepEmptyStates = parsedAtoms.pymol && options.frames && !options.onemol;
            // Keep metadata aligned when other parsers omit empty frames.
            const remapped = this.modelDatas ? [] as any[] : null;
            for (let i = 0; i < parsedAtoms.length; i++) {
                if (parsedAtoms[i].length || keepEmptyStates) {
                    this.frames.push(parsedAtoms[i]);
                    if (remapped) remapped.push(this.modelDatas[i] || null);
                }
            }
            if (remapped) {
                this.modelDatas = remapped;
                if (remapped[0]) this.modelData = remapped[0];
            }
            if (this.frames[0])
                this.atoms = this.frames[0];
        }

        else { //subsequent calls
            if (options.frames) { //add to new frame
                for (let i = 0; i < parsedAtoms.length; i++) {
                    this.frames.push(parsedAtoms[i]);
                }
            }
            else { //add atoms to current frame
                for (var i = 0; i < parsedAtoms.length; i++) {
                    this.addAtoms(parsedAtoms[i]);
                }
            }
        }

        for (let i = 0; i < this.frames.length; i++) {
            this.setAtomDefaults(this.frames[i]);
        }

        if (options.vibrate && options.vibrate.frames && options.vibrate.amplitude) {
            //fill in vibrational modes
            this.vibrate(options.vibrate.frames, options.vibrate.amplitude);
        }

        // Apply embedded 3DMOL_STYLE model-level styles from SDF parsing.
        // modelDatas was already remapped to match this.frames indices above.
        if (this.modelDatas) {
            for (let i = 0; i < this.modelDatas.length; i++) {
                if (this.modelDatas[i]?.style) {
                    this.setStyle({frame: i}, this.modelDatas[i].style, true);
                }
            }
        } else if (mData && mData.style) {
            this.setStyle({}, mData.style, true);
        }

        if (options.style) {
            this.setStyle({}, options.style);
        }
    };

    public setDontDuplicateAtoms(dup: boolean) {
        this.dontDuplicateAtoms = dup;
    };

    public setModelData(mData) {
        this.modelData = mData;
    };

    //return true if atom value matches property val
    private propertyMatches(atomval, val) {
        if (atomval == val) {
            return true;
        } else if (typeof (val) == 'string' && typeof (atomval) == 'number') {
            //support numerical integer ranges, e.g. resi: 3-7
            var match = val.match(/(-?\d+)\s*-\s*(-?\d+)/);
            if (match) {
                var lo = parseInt(match[1]);
                var hi = parseInt(match[2]);
                if (match && atomval >= lo && atomval <= hi) {
                    return true;
                }
            }
        }
        return false;
    };

    // make a deep copy of a selection object and create caches of expensive
    // selections.  We create a copy so caches are not attached to user
    // supplied objects where the user might change them invalidating the cache.
    // This does not support arbitrary
    // javascript objects, but support enough for eveything that is
    // used in selections: number, string, boolean, functions; as well
    // as arrays and nested objects with values of the aformentioned
    // types.
    private static deepCopyAndCache(selobject, model) {
        if (typeof selobject != 'object' || selobject == null || selobject instanceof GLModel) return selobject;
        if (selobject.__cache_created) return selobject; //already done
        const copy: any = {};
        for (const key in selobject) {
            const item = selobject[key];
            if (Array.isArray(item)) {
                // handle array separatly from other typeof == "object"
                // elements
                copy[key] = [];
                for (let i = 0; i < item.length; i++) {
                    copy[key].push(GLModel.deepCopyAndCache(item[i], model));
                }
            } else if (typeof item === "object" && key != "properties" && key != "model") {
                copy[key] = GLModel.deepCopyAndCache(item, model);
            } else {
                copy[key] = item;
            }

            //create caches of expensive selection types - the cache
            //stores the atoms matching the selection type
            if (key == "and" || key == "or") {
                // create a list of sets of matching atoms indexes for
                // each sub-selection
                const results = [];
                for (const subSelection of copy[key]) {
                    const set = new Set();
                    for (const match of model.selectedAtoms(subSelection)) {
                        set.add(match.index);
                    }
                    results.push(set);
                }

                if (key == "and") {
                    // get the intersection of two sets
                    const intersect = function (first, other) {
                        const result = new Set();
                        for (const elem of other) {
                            if (first.has(elem)) {
                                result.add(elem);
                            }
                        }
                        return result;
                    };

                    let intersection = new Set(results[0]);
                    for (const set of results.splice(1)) {
                        intersection = intersect(intersection, set);
                    }
                    copy[key].__cached_results = intersection;

                } else if (key == "or") {
                    const union = new Set();
                    for (const set of results) {
                        for (const elem of set) {
                            union.add(elem);
                        }
                    }

                    copy[key].__cached_results = union;
                }
            }

        }
        copy.__cache_created = true;
        return copy;
    };

    private static readonly ignoredKeys = new Set<string>(["props", "invert", "model", "frame", "byres", "expand", "within", "and", "or", "not"]);

    /** given a selection specification, return true if atom is selected.
     * Does not support context-aware selectors like expand/within/byres.
     *
     * @param {AtomSpec} atom
     * @param {AtomSelectionSpec} sel
     * @return {boolean}
     */
    public atomIsSelected(atom: AtomSpec, sel?: AtomSelectionSpec) {
        if (typeof (sel) === "undefined")
            return true; // undef gets all
        var invert = !!sel.invert;
        var ret = true;
        for (var key in sel) {
            if (key == "and" || key == "or" || key == "not") {  //boolean operators
                if (key == "not") {
                    if (this.atomIsSelected(atom, sel[key])) {
                        ret = false;
                        break;
                    }
                } else { //"or" and "and"
                    // these selections are expensive so when called via
                    //selectedAtoms shoudl be cached - but if atomIsSelected
                    //is called directly create the cache
                    if (sel[key].__cached_results === undefined) {
                        sel = GLModel.deepCopyAndCache(sel, this);
                    }

                    ret = sel[key].__cached_results.has(atom.index);
                    if (!ret) {
                        break;
                    }
                }

            } else if (key === 'predicate') { //a user supplied function for evaluating atoms
                if (!sel.predicate(atom)) {
                    ret = false;
                    break;
                }
            }
            else if (key == "properties" && atom[key]) {
                for (var propkey in sel.properties) {
                    if (propkey.startsWith("__cache")) continue;
                    if (typeof (atom.properties[propkey]) === 'undefined') {
                        ret = false;
                        break;
                    }
                    if (atom.properties[propkey] != sel.properties[propkey]) {
                        ret = false;
                        break;
                    }
                }
            }
            else if (key == "model") {
                let m = sel.model;
                if(typeof m  === 'number' && m < 0) {
                    m = this.viewer.getNextModelId()+m;
                }

                if (Array.isArray(m)) {  // handle list
                    let isokay = false;
                    for (let i = 0; i < m.length; i++) {
                        if(m[i] == this || m[i] == this.id) {
                            isokay = true;
                            break;
                        }
                    }
                    if (!isokay) {
                        ret = false;
                        break;
                    }
                } else {
                    if(m != this && m != this.id) {
                        ret = false;
                        break;
                    }
                }
            }
            else if (sel.hasOwnProperty(key) && !GLModel.ignoredKeys.has(key) && !key.startsWith('__cache')) {

                // if something is in sel, atom must have it
                if (typeof (atom[key]) === "undefined") {
                    ret = false;
                    break;
                }
                let isokay = false;
                if (key === "bonds") {
                    //special case counting number of bonds, for selecting nonbonded mostly
                    var val = sel[key];
                    if (val != atom.bonds.length) {
                        ret = false;
                        break;
                    }
                }
                else if (Array.isArray(sel[key])) {
                    // can be any of the listed values
                    var valarr = sel[key];
                    var atomval = atom[key];
                    for (let i = 0; i < valarr.length; i++) {
                        if (this.propertyMatches(atomval, valarr[i])) {
                            isokay = true;
                            break;
                        }
                    }
                    if (!isokay) {
                        ret = false;
                        break;
                    }
                } else { // single match
                    let val = sel[key];
                    if (!this.propertyMatches(atom[key], val)) {
                        ret = false;
                        break;
                    }
                }
            }
        }

        return invert ? !ret : ret;
    };


    private static squaredDistance(atom1: XYZ | AtomSpec, atom2: XYZ | AtomSpec) {
        var xd = atom2.x - atom1.x;
        var yd = atom2.y - atom1.y;
        var zd = atom2.z - atom1.z;
        return xd * xd + yd * yd + zd * zd;
    };

    /** returns a list of atoms in the expanded bounding box, but not in the current one
     *
     *  Bounding box:
     *
     *    [ [ xmin, ymin, zmin ],
     *      [ xmax, ymax, zmax ],
     *      [ xctr, yctr, zctr ] ]
     *
     **/
    private expandAtomList(atomList: AtomSpec[], amt: number) {

        if (amt <= 0) return atomList;

        var pb = getExtent(atomList, undefined); // previous bounding box
        var nb = [[], [], []]; // expanded bounding box

        for (var i = 0; i < 3; i++) {
            nb[0][i] = pb[0][i] - amt;
            nb[1][i] = pb[1][i] + amt;
            nb[2][i] = pb[2][i];
        }

        // look in added box "shell" for new atoms
        var expand = [];
        for (let i = 0; i < this.atoms.length; i++) {

            var x = this.atoms[i].x;
            var y = this.atoms[i].y;
            var z = this.atoms[i].z;

            if (x >= nb[0][0] && x <= nb[1][0] && y >= nb[0][1] && y <= nb[1][1] && z >= nb[0][2] && z <= nb[1][2]) {
                if (!(x >= pb[0][0] && x <= pb[1][0] && y >= pb[0][1] && y <= pb[1][1] && z >= pb[0][2] && z <= pb[1][2])) {
                    expand.push(this.atoms[i]);
                }
            }
        }
        return expand;
    };



    private static getFloat(val: string | number): number {
        if (typeof (val) === 'number')
            return val;
        else
            return parseFloat(val);
    }
    /** Return atoms matching a selection in this model.
     *
     * @param {AtomSelectionSpec} sel
     * @param {AtomSpec[]} [from] - Initial candidate atoms; defaults to the current frame.
     * @return {AtomSpec[]} References to the selected atoms.
     * @example
     $3Dmol.download("pdb:4wwy",viewer,{},function(){
              var atoms = viewer.selectedAtoms({chain:'A'});
              for(var i = 0, n = atoms.length; i < n; i++) {
                 atoms[i].b = 0.0;
              }
              viewer.setStyle({cartoon:{colorscheme:{prop:'b',gradient: 'roygb',min:0,max:30}}});
              viewer.render();
          });
     */
    public selectedAtoms(sel: AtomSelectionSpec, from?: AtomSpec[]): AtomSpec[] {
        var ret = [];

        // make a copy of the selection to allow caching results without
        // the possibility for the user to change the selection and this
        // code not noticing the changes
        sel = GLModel.deepCopyAndCache(sel || {}, this);

        if (!from) from = this.atoms;
        var aLength = from.length;
        for (var i = 0; i < aLength; i++) {
            var atom = from[i];
            if (atom) {
                if (this.atomIsSelected(atom, sel))
                    ret.push(atom);
            }
        }

        // expand selection by some distance
        if (sel.hasOwnProperty("expand")) {
            // get atoms in expanded bounding box
            const exdist: number = GLModel.getFloat(sel.expand);
            let expand = this.expandAtomList(ret, exdist);
            let retlen = ret.length;
            const thresh = exdist * exdist;
            for (let i = 0; i < expand.length; i++) {
                for (let j = 0; j < retlen; j++) {

                    var dist = GLModel.squaredDistance(expand[i], ret[j]);
                    if (dist < thresh && dist > 0) {
                        ret.push(expand[i]);
                    }
                }
            }
        }

        // selection within distance of sub-selection
        if (sel.hasOwnProperty("within") && sel.within.hasOwnProperty("sel") &&
            sel.within.hasOwnProperty("distance")) {

            // get atoms in second selection
            var sel2 = this.selectedAtoms(sel.within.sel, this.atoms);
            var within = {};
            const dist = GLModel.getFloat(sel.within.distance);
            const thresh = dist * dist;
            for (let i = 0; i < sel2.length; i++) {
                for (let j = 0; j < ret.length; j++) {

                    let dist = GLModel.squaredDistance(sel2[i], ret[j]);
                    if (dist < thresh && dist > 0) {
                        within[j] = 1;
                    }
                }
            }
            var newret = [];
            if (sel.within.invert) {
                for (let j = 0; j < ret.length; j++) {
                    if (!within[j]) newret.push(ret[j]);
                }
            } else {
                for (let j in within) {
                    newret.push(ret[j]);
                }
            }
            ret = newret;
        }

        // byres selection flag
        if (sel.hasOwnProperty("byres")) {

            // Keep track of visited residues, visited atoms, and atom stack
            var vResis = {};
            var vAtoms = [];
            var stack = [];

            for (let i = 0; i < ret.length; i++) {

                // Check if atom is part of a residue, and that the residue hasn't been traversed yet
                let atom = ret[i];
                var c = atom.chain;
                var r = atom.resi;
                if (vResis[c] === undefined) vResis[c] = {};
                if (atom.hasOwnProperty("resi") && vResis[c][r] === undefined) {

                    // Perform a depth-first search of atoms with the same resi
                    vResis[c][r] = true;
                    stack.push(atom);
                    while (stack.length > 0) {
                        atom = stack.pop();
                        c = atom.chain;
                        r = atom.resi;
                        if (vAtoms[atom.index] === undefined) {
                            vAtoms[atom.index] = true;
                            for (var j = 0; j < atom.bonds.length; j++) {
                                var atom2 = this.atoms[atom.bonds[j]];
                                if (vAtoms[atom2.index] === undefined && atom2.hasOwnProperty("resi") && atom2.chain == c && atom2.resi == r) {
                                    stack.push(atom2);
                                    ret.push(atom2);
                                }
                            }
                        }
                    }
                }
            }
        }

        return ret;
    };


    /** Add atoms to the current frame, remapping bonds among the supplied atoms.
     * Missing input indices and serials are filled in on newatoms. Atom records are
     * shallow-copied; existing nested properties and styles may remain shared. Bonds
     * to atoms outside newatoms are discarded; no bonds are inferred automatically.
     *
     * @param {AtomSpec[]} newatoms
     * @example
     * var atoms = [{elem: 'C', x: 0, y: 0, z: 0, bonds: [1,2], bondOrder: [1,2]}, {elem: 'O', x: -1.5, y: 0, z: 0, bonds: [0]},{elem: 'O', x: 1.5, y: 0, z: 0, bonds: [0], bondOrder: [2]}];

        viewer.setBackgroundColor(0xffffffff);
        var m = viewer.addModel();
        m.addAtoms(atoms);
        m.setStyle({},{stick:{}});
        viewer.zoomTo();
        viewer.render();
     */
    public addAtoms(newatoms: AtomSpec[]) {
        this.molObj = null;
        var start = this.atoms.length;
        var indexmap = [];
        // mapping from old index to new index
        var i;
        for (i = 0; i < newatoms.length; i++) {
            if (typeof (newatoms[i].index) == "undefined")
                newatoms[i].index = i;
            if (typeof (newatoms[i].serial) == "undefined")
                newatoms[i].serial = i;
            indexmap[newatoms[i].index] = start + i;
        }

        // copy and push newatoms onto atoms
        for (i = 0; i < newatoms.length; i++) {
            var olda = newatoms[i];
            var nindex = indexmap[olda.index];
            var a = extend({}, olda);
            a.index = nindex;
            a.bonds = [];
            a.bondOrder = [];
            a.model = this.id;
            a.style = a.style || deepCopy(GLModel.defaultAtomStyle);
            if (typeof (a.color) == "undefined")
                a.color = this.ElementColors[a.elem] || this.defaultColor;
            // copy over all bonds contained in selection,
            // updating indices appropriately
            var nbonds = olda.bonds ? olda.bonds.length : 0;
            for (var j = 0; j < nbonds; j++) {
                var neigh = indexmap[olda.bonds[j]];
                if (typeof (neigh) != "undefined") {
                    a.bonds.push(neigh);
                    a.bondOrder.push(olda.bondOrder ? olda.bondOrder[j] : 1);
                }
            }
            this.atoms.push(a);
        }
    };

    /** Assign bonds based on atomic coordinates.
     *  This currently uses a primitive distance-based algorithm that does not
     * consider valence constraints and will only create single bonds.
     */
    public assignBonds() {
        assignBonds(this.atoms, { assignBonds: true });
    }

    /** Remove specified atoms from the current frame and update bond indices.
     * Distinct local frames remain independent, as with addAtoms(). For remote
     * trajectories, surviving atoms retain their original coordinate slots.
     *
     * @param {AtomSpec[]} badatoms - list of atoms
     */
    public removeAtoms(badatoms: AtomSpec[]) {
        // make map of all baddies
        var baddies = [];
        var i;
        for (i = 0; i < badatoms.length; i++) {
            baddies[badatoms[i].index] = true;
        }

        // create list of good atoms
        const newatoms: AtomSpec[] = [];
        const remote = this.frames.url !== undefined;
        const previousMap: number[] | undefined = this.frames.atomIndexMap;
        const atomIndexMap: number[] = [];
        for (i = 0; i < this.atoms.length; i++) {
            var a = this.atoms[i];
            if (!baddies[a.index]) {
                newatoms.push(a);
                if (remote) atomIndexMap.push(previousMap ? previousMap[i] : i);
            }
        }
        if (newatoms.length === this.atoms.length) return;

        // Ignore pending downloads that were requested for the old topology.
        this.frameRequest++;
        if (remote) this.frames.atomIndexMap = atomIndexMap;
        // Preserve the stored current frame instead of leaving its old atoms behind.
        this.atoms.length = 0;
        // and add back in to get updated bonds
        this.addAtoms(newatoms);
        if (this.atomdfs) this.setupDFS();
    };


    /** Set the style of selected atoms. With one argument, treat it as the style
     * and select all atoms. By default this replaces all representations on matching
     * atoms; add=true merges representation properties. Applies to every loaded
     * frame unless sel.frame selects one. Call viewer.render() to display changes.
     *
     * @param {AtomSelectionSpec|AtomStyleSpec|string} sel - Selection, or style when used alone.
     * @param {AtomStyleSpec|string} [style] - Style object or style specification string.
     * @param {boolean} [add=false] - Merge into the current style instead of replacing it.
     @example
    $3Dmol.download("pdb:4UB9",viewer,{},function(){
              viewer.setBackgroundColor(0xffffffff);

              viewer.setStyle({chain:'A'},{line:{hidden:true,colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.Sinebow($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'B'},{line:{colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.Sinebow($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'C'},{cross:{hidden:true,colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.Sinebow($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'D'},{cross:{colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.RWB($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'E'},{cross:{radius:2.0,colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.RWB($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'F'},{stick:{hidden:true,colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.RWB($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'G'},{stick:{radius:0.8,colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.ROYGB($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.setStyle({chain:'H'},{stick:{singleBonds:true,colorscheme:{prop:'b',gradient: new $3Dmol.Gradient.ROYGB($3Dmol.getPropertyRange(viewer.selectedAtoms(),'b'))}}});
              viewer.render();
          });
     */
    public setStyle(sel: AtomSelectionSpec | AtomStyleSpec | string, style?: AtomStyleSpec | string, add?) {

        if (typeof (style) === 'undefined' && typeof (add) == 'undefined') {
            //if a single argument is provided, assume it is a style and select all
            style = sel as AtomStyleSpec | string;
            sel = {};
        }
        sel = sel as AtomSelectionSpec;
        //if type is just a string, promote it to an object
        if (typeof (style) === 'string') {
            style = specStringToObject(style);
        }

        var changedAtoms = false;
        // somethings we only calculate if there is a change in a certain
        // style, although these checks will only catch cases where both
        // are either null or undefined
        var that = this;
        var setStyleHelper = function (atomArr) {
            var selected = that.selectedAtoms(sel as AtomSelectionSpec, atomArr);
            for (let i = 0; i < atomArr.length; i++) {
                if (atomArr[i]) atomArr[i].capDrawn = false; //reset for proper stick render
            }

            for (let i = 0; i < selected.length; i++) {
                changedAtoms = true;
                if (selected[i].clickable || selected[i].hoverable)
                    selected[i].intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };


                if (!add) selected[i].style = {};
                for (let s in style as AtomStyleSpec) {
                    if (style.hasOwnProperty(s)) {
                        selected[i].style[s] = selected[i].style[s] || {}; //create distinct object for each atom
                        Object.assign(selected[i].style[s], style[s]);
                    }
                }
            }
        };

        if (sel.frame !== undefined && sel.frame < this.frames.length) { //set specific frame only
            let frame = sel.frame;
            if (frame < 0) frame = this.frames.length + frame;
            setStyleHelper(this.frames[frame]);
        } else {
            setStyleHelper(this.atoms);
            for (var i = 0; i < this.frames.length; i++) {
                if (this.frames[i] !== this.atoms) setStyleHelper(this.frames[i]);
            }
        }
        if (changedAtoms)
            this.molObj = null; //force rebuild

    };

    /** Set clickable and callback of selected atoms
     *
     * @param {AtomSelectionSpec} sel - atom selection to apply clickable settings to
     * @param {boolean} clickable - whether click-handling is enabled for the selection
     * @param {function} callback - Handler with the arguments documented by AtomSpec.callback.

     */
    public setClickable(sel: AtomSelectionSpec, clickable: boolean, callback) {

        // make sure clickable is a boolean
        clickable = !!clickable;
        callback = makeFunction(callback);
        if (callback === null) {
            console.log("Callback is not a function");
            return;
        }

        var selected = this.selectedAtoms(sel, this.atoms);
        var len = selected.length;
        for (let i = 0; i < len; i++) {

            selected[i].intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
            selected[i].clickable = clickable;
            if (callback) selected[i].callback = callback;

        }

        if (len > 0) this.molObj = null; // force rebuild to get correct intersection shapes
    };

    /** Set hoverable and callback of selected atoms
    *
    * @param {AtomSelectionSpec} sel - atom selection to apply hoverable settings to
    * @param {boolean} hoverable - whether hover-handling is enabled for the selection
    * @param {function} hover_callback - Handler with the arguments documented by AtomSpec.hover_callback.
    * @param {function} unhover_callback - Handler with the arguments documented by AtomSpec.unhover_callback.
    */
    public setHoverable(sel: AtomSelectionSpec, hoverable: boolean, hover_callback, unhover_callback) {

        // make sure hoverable is a boolean
        hoverable = !!hoverable;
        hover_callback = makeFunction(hover_callback);
        unhover_callback = makeFunction(unhover_callback);

        // report to console if hover_callback is not a valid function
        if (hover_callback === null) {
            console.log("Hover_callback is not a function");
            return;
        }
        // report to console if unhover_callback is not a valid function
        if (unhover_callback === null) {
            console.log("Unhover_callback is not a function");
            return;
        }

        var selected = this.selectedAtoms(sel, this.atoms);
        var len = selected.length;
        for (let i = 0; i < len; i++) {

            selected[i].intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
            selected[i].hoverable = hoverable;
            if (hover_callback) selected[i].hover_callback = hover_callback;
            if (unhover_callback) selected[i].unhover_callback = unhover_callback;

        }

        if (len > 0) this.molObj = null; // force rebuild to get correct intersection shapes
    };

    /** enable context menu of selected atoms
     *
     * @param {AtomSelectionSpec} sel - atom selection to apply context-menu settings to
     * @param {boolean} contextMenuEnabled - whether contextMenu-handling is enabled for the selection
     */
    public enableContextMenu(sel: AtomSelectionSpec, contextMenuEnabled) {
        // make sure contextMenuEnabled is a boolean
        contextMenuEnabled = !!contextMenuEnabled;

        var i;
        var selected = this.selectedAtoms(sel, this.atoms);
        var len = selected.length;
        for (i = 0; i < len; i++) {

            selected[i].intersectionShape = { sphere: [], cylinder: [], line: [], triangle: [] };
            selected[i].contextMenuEnabled = contextMenuEnabled;
        }

        if (len > 0) this.molObj = null; // force rebuild to get correct intersection shapes
    };

    /** given a mapping from element to color, set atom colors
     *
     * @param {AtomSelectionSpec} sel
     * @param {object} colors
     */
    public setColorByElement(sel: AtomSelectionSpec, colors) {

        if (this.molObj !== null && GLModel.sameObj(colors, this.lastColors))
            return; // don't recompute
        this.lastColors = colors;
        var atoms = this.selectedAtoms(sel, atoms);
        if (atoms.length > 0)
            this.molObj = null; // force rebuild
        for (var i = 0; i < atoms.length; i++) {
            var a = atoms[i];
            if (typeof (colors[a.elem]) !== "undefined") {
                a.color = colors[a.elem];
            }
        }
    };

    /** Set base atom colors from a numeric property in the current frame.
     * Explicit style colors, colorschemes, or color functions can override these colors.
     * Missing properties leave the atom color unchanged. Call viewer.render() after updating.
     *
     * @param {AtomSelectionSpec} sel - Atoms to color.
     * @param {string} prop - Property name; atom.properties is checked before top-level fields.
     * @param {Gradient|string} scheme - Gradient object or name from builtinGradients.
     * @param {number[]} [range] - Minimum and maximum. Defaults to the gradient range,
     * then the range of the selected atoms; supply one shared range to compare models.
     * @example
     * var model = viewer.addModel();
     * model.addAtoms([
     *   {elem: "C", x: -3, y: 0, z: 0, properties: {score: -1}},
     *   {elem: "C", x: 0, y: 0, z: 0, properties: {score: 0}},
     *   {elem: "C", x: 3, y: 0, z: 0, properties: {score: 1}}
     * ]);
     * model.setStyle({}, {sphere: {radius: 1}});
     * model.setColorByProperty({}, "score", "rwb", [-1, 1]);
     * viewer.zoomTo();
     * viewer.render();
     */
    public setColorByProperty(sel: AtomSelectionSpec, prop: string, scheme: Gradient | string, range?) {
        var i, a;
        var atoms = this.selectedAtoms(sel, atoms);
        this.lastColors = null; // don't bother memoizing
        if (atoms.length > 0)
            this.molObj = null; // force rebuild

        let gradient: GradientType;
        if (typeof scheme === 'string') {
            if (Object.prototype.hasOwnProperty.call(Gradient.builtinGradients, scheme)) {
                gradient = new Gradient.builtinGradients[scheme]();
            } else {
                console.warn("Unknown gradient; using RWB.", scheme);
                // Keep the existing automatic property range for named gradients.
                gradient = new Gradient.RWB();
            }
        } else {
            gradient = Gradient.getGradient(scheme);
        }
        if (!range) { //no explicit range, get from scheme
            range = gradient.range();
        }

        if (!range) { //no range in scheme, compute the range for this model
            range = getPropertyRange(atoms, prop);
        }
        // now apply colors using scheme
        for (i = 0; i < atoms.length; i++) {
            a = atoms[i];
            var val = getAtomProperty(a, prop);
            if (val != null) {
                a.color = gradient.valueToHex(parseFloat(val), range);
            }
        }
    };

    /**
     * @deprecated use setStyle and colorfunc attribute
     * @param {AtomSelectionSpec} sel - selection object
     * @param {function} colorfun - function receiving an atom and returning its color
     @example
      $3Dmol.download("pdb:4UAA",viewer,{},function(){
              viewer.setBackgroundColor(0xffffffff);
              var colorAsSnake = function(atom) {
                return atom.resi % 2 ? 'white': 'green'
              };

              viewer.setStyle( {}, { cartoon: {colorfunc: colorAsSnake }});

              viewer.render();
          });

     */
    public setColorByFunction(sel: AtomSelectionSpec, colorfun) {
        var atoms = this.selectedAtoms(sel, atoms);
        if (typeof (colorfun) !== 'function')
            return;
        this.lastColors = null; // don't bother memoizing
        if (atoms.length > 0)
            this.molObj = null; // force rebuild

        // now apply colorfun
        for (let i = 0; i < atoms.length; i++) {
            let a = atoms[i];
            a.color = colorfun(a);
        }
    };

    /** Convert the model into an object in the format of a ChemDoodle JSON model.
     *
     * @param {boolean} [includeStyles=false] - Whether to include style information.
     * @return {Object}
     */
    public toCDObject(includeStyles: boolean = false) {
        var out: any = { a: [], b: [] };
        if (includeStyles) {
            out.s = [];
        }
        for (let i = 0; i < this.atoms.length; i++) {
            let atomJSON: any = {};
            let atom = this.atoms[i];
            atomJSON.x = atom.x;
            atomJSON.y = atom.y;
            atomJSON.z = atom.z;
            if (atom.elem != "C") {
                atomJSON.l = atom.elem;
            }
            if (includeStyles) {
                var s = 0;
                while (s < out.s.length &&
                    (JSON.stringify(atom.style) !== JSON.stringify(out.s[s]))) {
                    s++;
                }
                if (s === out.s.length) {
                    out.s.push(atom.style);
                }
                if (s !== 0) {
                    atomJSON.s = s;
                }
            }

            out.a.push(atomJSON);

            for (let b = 0; b < atom.bonds.length; b++) {
                let firstAtom = i;
                let secondAtom = atom.bonds[b];
                if (firstAtom >= secondAtom)
                    continue;
                let bond: any = {
                    b: firstAtom,
                    e: secondAtom
                };
                let bondOrder = atom.bondOrder[b];
                if (bondOrder != 1) {
                    bond.o = bondOrder;
                }
                out.b.push(bond);
            }
        }
        return out;
    };


    /** Push the atoms' current coordinates into the existing geometry without rebuilding it.
     *
     * Intended for animation: mutate `model.selectedAtoms()` / `model.atoms` x/y/z however you
     * like (linear interpolation between two conformations, torsion-space folding, MD frames)
     * and then call this to update rendered positions. Atom order, bonds, styles, colors, radii
     * and assembly metadata must stay fixed; this method does not validate those values.
     * By default, setFrame and setCoordinates
     * invalidate geometry for rebuilding; setFrame's fast option also uses this method.
     * Here only position data changes, so colors, radii, per-atom alphas and face indices
     * are left alone and the renderer respecifies just the affected buffers.
     *
     * Covers sphere imposters, solid single-bond stick imposters (including their joint caps
     * and color-split half-bonds), single-bond lines and their picking shapes (atom spheres,
     * click spheres, single-bond cylinders/end spheres and bond line points). Cartoon, cross,
     * aromatic rings, dashed or offset bonds, instanced and tessellated geometry require
     * regeneration, as do models whose interactive atoms lack complete picking recipes.
     * Viewer-managed surfaces are not updated by this method. Requires
     * that the model has already been rendered once, since there is otherwise no geometry to
     * update.
     *
     * @return true if positions were written. False means nothing was touched and the caller
     *         should fall back to a full rebuild: either the model has not been rendered yet,
     *         nothing trackable is styled, picking needs rebuilding, or the geometry contains
     *         something the coordinate recipes cannot update completely.
     */
    public syncAtomPositions(opts?: { scale?: (atom: AtomSpec) => number; bondThreshold?: number; }): boolean {
        var map = this._coordMap;
        if (this.molObj === null || map === null || map.length === 0) return false;
        if (!this._coordMapComplete) return false;   // partial update would be worse than none
        // The current atom list must be the same shape as the one the recipe was recorded
        // against; a different length means indices would land on the wrong atoms.
        var atoms = this.atoms;
        if (atoms.length !== this._coordAtomCount) return false;
        // Interactive atoms need complete picking recipes built for them; refuse before touching
        // any buffers if any atom is missing or picking cannot be updated in place.
        var hasInteractive = false;
        for (let i = 0; i < atoms.length; i++) {
            const atom = atoms[i];
            if (!atom) return false;
            if (atom.clickable || atom.hoverable || atom.contextMenuEnabled) {
                hasInteractive = true;
                if ((atom.clickable || atom.hoverable) && (!this._pickShapes || !this._pickShapes[i])) {
                    return false;
                }
            }
        }
        var pickMap = this._pickMap;
        if (hasInteractive && (!this._pickMapComplete || pickMap === null || pickMap.length === 0)) {
            return false;
        }

        var scale = opts && opts.scale;
        var bondThreshold = (opts && opts.bondThreshold !== undefined) ? opts.bondThreshold : 0.5;
        var dirtyV = [], dirtyN = [];
        for (var i = 0, n = map.length; i < n; i++) {
            var rec = map[i];
            var target = (rec.arr === GLModel.ARR_NORMAL) ? rec.geoGroup.normalArray : rec.geoGroup.vertexArray;
            if (!target) continue;

            // p = a1 + (a2 - a1) * t. For spheres and stick caps a1 === a2 and t === 0, so this
            // collapses to the atom centre; for a whole bond it is the two endpoints; for a
            // half-bond the midpoint falls out of t = 0.5 against the CURRENT atom positions,
            // which is why the joint tracks correctly as the structure moves.
            var a1 = atoms[rec.a1], a2 = atoms[rec.a2], t = rec.t;

            // With a reveal in progress, a bond whose endpoints have not appeared yet would
            // otherwise hang in empty space. Collapsing both its vertices onto a1 gives a
            // zero-length segment, which draws nothing -- the cheapest way to hide geometry
            // that has no opacity channel of its own. Spheres are unaffected (a1 === a2).
            // bondThreshold sets how grown BOTH endpoints must be before their bond appears:
            // low values make bonds lead the atoms, high values make them follow.
            if (scale && (scale(a1) < bondThreshold || scale(a2) < bondThreshold)) t = 0;

            var x = a1.x + (a2.x - a1.x) * t;
            var y = a1.y + (a2.y - a1.y) * t;
            var z = a1.z + (a2.z - a1.z) * t;

            var o = rec.start * 3;
            for (var k = 0; k < rec.count; k++, o += 3) {
                target[o] = x;
                target[o + 1] = y;
                target[o + 2] = z;
            }

            var list = (rec.arr === GLModel.ARR_NORMAL) ? dirtyN : dirtyV;
            if (list.indexOf(rec.geometry) < 0) list.push(rec.geometry);
        }

        if (dirtyV.length === 0 && dirtyN.length === 0) return false;

        // Only position data is dirty. Leaving elements and colors clean is what lets the
        // renderer take its bufferSubData path instead of reallocating every array in the group.
        for (var d = 0; d < dirtyV.length; d++) dirtyV[d].verticesNeedUpdate = true;
        for (var e = 0; e < dirtyN.length; e++) dirtyN[e].normalsNeedUpdate = true;

        if (hasInteractive && pickMap) {
            for (var p = 0, np = pickMap.length; p < np; p++) {
                var prec = pickMap[p];
                var pa1 = atoms[prec.a1], pa2 = atoms[prec.a2], pt = prec.t;
                if (scale && (scale(pa1) < bondThreshold || scale(pa2) < bondThreshold)) pt = 0;

                var px = pa1.x + (pa2.x - pa1.x) * pt;
                var py = pa1.y + (pa2.y - pa1.y) * pt;
                var pz = pa1.z + (pa2.z - pa1.z) * pt;

                if (prec.which === GLModel.PICK_SPHERE) {
                    (prec.shape as Sphere).center.set(px, py, pz);
                } else if (prec.which === GLModel.PICK_CYL_C1) {
                    (prec.shape as Cylinder).c1.set(px, py, pz);
                } else if (prec.which === GLModel.PICK_CYL_C2) {
                    var cyl = prec.shape as Cylinder;
                    cyl.c2.set(px, py, pz);
                    cyl.direction.subVectors(cyl.c2, cyl.c1).normalize();
                } else {
                    (prec.shape as Vector3).set(px, py, pz);
                }
            }
            if (this._pickShapes) {
                for (var s = 0; s < atoms.length; s++) {
                    if (this._pickShapes[s] && (atoms[s].clickable || atoms[s].hoverable) &&
                        atoms[s].intersectionShape !== this._pickShapes[s]) {
                        atoms[s].intersectionShape = this._pickShapes[s];
                    }
                }
            }
        }

        return true;
    };

    /** @deprecated Renamed to syncAtomPositions() once it grew beyond spheres. */
    public syncSpherePositions(): boolean { return this.syncAtomPositions(); };

    /** Rescale sphere-imposter radii in place, without rebuilding geometry.
     *
     * `scale` is called once per sphere-styled atom and returns a multiplier on the radius that
     * atom was built with: 0 hides it, 1 is its natural size. Intended for entrance animations
     * (grow atoms in) and any effect that changes size without changing what is drawn.
     *
     * This works because a sphere imposter has no radius uniform and no radius buffer of its
     * own -- the radius IS the billboard quad's extent, stored as the four corner offsets in the
     * normal array. Rewriting those corners resizes the sphere, and since only normals go dirty
     * the renderer respecifies one buffer instead of reallocating the group.
     *
     * @return true if radii were written, false if there is nothing to update (no prior render,
     *         or no sphere-imposter atoms in this model).
     */
    public syncSphereRadii(scale: (atom: AtomSpec) => number): boolean {
        var map = this._sphereRadiusMap;
        if (this.molObj === null || map === null || map.length === 0) return false;
        var atoms = this.atoms;
        if (atoms.length !== this._coordAtomCount) return false;

        var dirty = [];
        for (var i = 0, n = map.length; i < n; i++) {
            var rec = map[i];
            var normalArray = rec.geoGroup.normalArray;
            if (!normalArray) continue;

            var r = rec.radius * scale(atoms[rec.atom]);
            var o = rec.startv * 3;
            // corner order must match drawSphereImposter exactly, or the quad turns inside out
            normalArray[o + 0] = -r; normalArray[o + 1] = r;
            normalArray[o + 3] = -r; normalArray[o + 4] = -r;
            normalArray[o + 6] = r;  normalArray[o + 7] = -r;
            normalArray[o + 9] = r;  normalArray[o + 10] = r;

            if (dirty.indexOf(rec.geometry) < 0) dirty.push(rec.geometry);
        }

        for (var d = 0; d < dirty.length; d++) dirty[d].normalsNeedUpdate = true;
        return dirty.length > 0;
    };

    /** Keep translucent sphere and stick imposters on the per-vertex alpha path even when they
     * all share one opacity, so their opacity can later be changed in place with
     * syncAtomOpacities().
     *
     * Without this, a model whose spheres (or sticks) all have the same opacity renders through
     * a single translucent material (the long-standing behaviour), which has no per-atom channel
     * to update. Atoms styled fully opaque (opacity 1) still go to the opaque mesh and cannot be
     * faded in place, so give atoms that will fade a starting opacity below 1 (e.g. 0.99).
     * Applies to this model only. Off by default. Changing the setting draws nothing itself: it
     * marks the model's geometry for a rebuild, which happens on the next viewer.render().
     *
     * @param {boolean} animated - true (the default) to opt in, false to return to the
     *        single-material path
     */
    public setOpacityAnimated(animated: boolean = true) {
        if (this._opacityAnimated !== animated) {
            this._opacityAnimated = animated;
            this.molObj = null;
        }
    };

    /** Change sphere- and stick-imposter opacities in place, without rebuilding geometry.
     *
     * `opacity` is called for each translucent sphere imposter, half-stick and joint cap with
     * the atom it belongs to, and returns that atom's new opacity, clamped to [0, 1]. Only the
     * per-vertex alpha buffer is rewritten and re-uploaded, so this is cheap enough to call
     * every animation frame. Like syncSphereRadii() the change is transient: it does not touch
     * atom styles, and a rebuild restores the styled opacities.
     *
     * Only atoms that were built translucent are covered: they live in the per-atom opacity
     * meshes (issue #166). The sphere mesh exists when sphere opacities disagree, the stick mesh
     * when stick opacities do, and both for any translucent value after setOpacityAnimated().
     * Each half of a bond belongs to its own atom. Requires a prior render.
     *
     * This call only writes the new values into the model's existing buffers; nothing is drawn
     * until the next viewer.render(), which uploads the alpha buffer alone and redraws.
     *
     * @return true if opacities were written, false if there is nothing to update (no prior
     *         render, a changed atom list, or no translucent sphere or stick imposters in this
     *         model).
     */
    public syncAtomOpacities(opacity: (atom: AtomSpec) => number): boolean {
        var spheres = this._sphereAlphaMap || [], sticks = this._stickAlphaMap || [];
        var ns = spheres.length, n = ns + sticks.length;
        if (this.molObj === null || n === 0) return false;
        var atoms = this.atoms;
        if (atoms.length !== this._coordAtomCount) return false;

        var dirty = [];
        for (var i = 0; i < n; i++) {
            var rec = (i < ns) ? spheres[i] : sticks[i - ns];   // spheres, then the stick twin
            var alphaArray = rec.geoGroup.alphaArray;
            if (!alphaArray) continue;

            var a = +opacity(atoms[rec.atom]);
            a = a > 1 ? 1 : (a >= 0 ? a : 0);   // NaN falls to 0 rather than poisoning the buffer
            var o = rec.startv;                 // stride 1: indexed by vertex, not by float offset
            alphaArray[o] = a; alphaArray[o + 1] = a; alphaArray[o + 2] = a; alphaArray[o + 3] = a;

            if (dirty.indexOf(rec.geometry) < 0) dirty.push(rec.geometry);
        }

        for (var d = 0; d < dirty.length; d++) dirty[d].alphasNeedUpdate = true;
        return dirty.length > 0;
    };

    /** Change sphere- and stick-imposter colors in place, without rebuilding geometry.
     *
     * The sibling of syncAtomOpacities(): `color` is called for the same pieces, with the atom
     * each belongs to, and returns that atom's new color as a 0xRRGGBB number, or
     * null/undefined to leave it as it is. Like opacity, the change is transient: atom styles
     * are untouched, and a rebuild restores the styled colors.
     *
     * It covers the same atoms as syncAtomOpacities(): those in the per-atom opacity meshes
     * (issue #166), which exist when sphere or stick opacities disagree, or for any translucent
     * value after setOpacityAnimated(). Requires a prior render. Nothing is drawn until the next
     * viewer.render(), which uploads the color buffer alone and redraws.
     *
     * @return true if colors were written, false if there is nothing to update (no prior
     *         render, a changed atom list, no translucent sphere or stick imposters in this
     *         model, or every atom left as it is).
     */
    public syncAtomColors(color: (atom: AtomSpec) => number | null | undefined): boolean {
        var spheres = this._sphereAlphaMap || [], sticks = this._stickAlphaMap || [];
        var ns = spheres.length, n = ns + sticks.length;
        if (this.molObj === null || n === 0) return false;
        var atoms = this.atoms;
        if (atoms.length !== this._coordAtomCount) return false;

        var dirty = [];
        for (var i = 0; i < n; i++) {
            var rec = (i < ns) ? spheres[i] : sticks[i - ns];   // spheres, then the stick twin
            var colorArray = rec.geoGroup.colorArray;
            if (!colorArray) continue;

            var c = color(atoms[rec.atom]);
            if (c === null || c === undefined) continue;
            var r = ((c >> 16) & 255) / 255, g = ((c >> 8) & 255) / 255, b = (c & 255) / 255;
            // A stick imposter's color is sign-coded, negative and never zero: red and green
            // where an end is cut, blue at vertices 2 and 3, the cylinder's far end (see
            // drawStickImposter). The signs stay; only the magnitudes change.
            var isStick = i >= ns && sticks[i - ns].stick;
            var neg = function (x) { return x === 0 ? -0.0001 : -x; };
            for (var v = 0; v < 4; v++) {           // the imposter's four corners, stride 3
                var o = (rec.startv + v) * 3;
                colorArray[o] = (isStick && colorArray[o] < 0) ? neg(r) : r;
                colorArray[o + 1] = (isStick && colorArray[o + 1] < 0) ? neg(g) : g;
                colorArray[o + 2] = (isStick && v >= 2) ? neg(b) : b;
            }

            if (dirty.indexOf(rec.geometry) < 0) dirty.push(rec.geometry);
        }

        for (var d = 0; d < dirty.length; d++) dirty[d].colorsOnlyNeedUpdate = true;
        return dirty.length > 0;
    };

    /** Manage this model's renderable object in the supplied group, rebuilding it when necessary.
     *
     * @param {Object3D} group
     * @param {Object} options
     */
    public globj(group, options) {
        if (this.molObj === null || options.regen) { // have to regenerate
            this.molObj = this.createMolObj(this.atoms, options);
            if (this.renderedMolObj) { // previously rendered, remove
                group.remove(this.renderedMolObj);
                disposeObjectResources(this.renderedMolObj);
                this.renderedMolObj = null;
            }
            this.renderedMolObj = this.molObj.clone();
            if (this.hidden) {
                this.renderedMolObj.setVisible(false);
                this.molObj.setVisible(false);
            }
            group.add(this.renderedMolObj);
        }
    };

    /** @internal Build real triangles without replacing the live model's picking and animation caches. */
    public createExportObject(): Object3D {
        const copy = new GLModel(this.id, this.options);
        copy.modelData = this.modelData;
        copy.dontDuplicateAtoms = this.dontDuplicateAtoms;
        copy.atoms = this.atoms.map(atom => ({ ...atom, clickable: false, hoverable: false }));
        return copy.createMolObj(copy.atoms, { supportsImposters: false, supportsAIA: false });
    }

    /** return a VRML string representation of the model.  Does not include VRML header information
     * @return {string} VRML text without a header.
     */
    public exportVRML() {
        //todo: export spheres and cylinder objects instead of all mesh
        var tmpobj = this.createMolObj(this.atoms, { supportsImposters: false, supportsAIA: false });
        return tmpobj.vrml();
    };

    /** Remove any renderable mol object from scene
     *
     * @param {Object3D} group
     */
    public removegl(group) {
        if (this.renderedMolObj) {
            group.remove(this.renderedMolObj);
            disposeObjectResources(this.renderedMolObj);
            this.renderedMolObj = null;
        }
        this.molObj = null;
    };

    /** Whether this model is hidden from the viewer. */
    public isHidden(): boolean {
        return !!this.hidden;
    }

    /**
     * Don't show this model in future renderings. Keep all styles and state
     * so it can be efficiencly shown again.
     *
     * * @see GLModel#show

     * @example
        $3Dmol.download("pdb:3ucr",viewer,{},function(){
        viewer.setStyle({},{stick:{}});
        viewer.getModel().hide();
        viewer.render();
        });
     */
    public hide() {
        this.hidden = true;
        if (this.renderedMolObj) this.renderedMolObj.setVisible(false);
        if (this.molObj) this.molObj.setVisible(false);
    };

    /**
     * Unhide a hidden model
     * @see GLModel#hide
     * @example
        $3Dmol.download("pdb:3ucr",viewer,{},function(){
        viewer.setStyle({},{stick:{}});
        viewer.getModel().hide();
        viewer.render(  )
        viewer.getModel().show()
        viewer.render();
        });
     */
    public show() {
        this.hidden = false;
        if (this.renderedMolObj) this.renderedMolObj.setVisible(true);
        if (this.molObj) this.molObj.setVisible(true);
    };


    /** Create labels for atoms that show the value of the passed property.
     *
     * @param {String} prop - property name
     * @param {AtomSelectionSpec} sel
     * @param {LabelSpec} style
     */
    public addPropertyLabels(prop: string, sel: AtomSelectionSpec, style: LabelSpec) {
        let atoms = this.selectedAtoms(sel);
        let viewer = this.viewer;
        for (let i = 0; i < atoms.length; i++) {
            let a = atoms[i];
            var label = null;
            if (typeof (a[prop]) != 'undefined') {
                label = String(a[prop]);
            } else if (typeof (a.properties[prop]) != 'undefined') {
                label = String(a.properties[prop]);
            }

            if (label != null) {
                let mystyle = deepCopy(style);
                mystyle.position = a;
                viewer.addLabel(label, mystyle);
            }
        }
    };


    /** Create labels for residues of selected atoms.
     * Creates one label at the arithmetic mean of the selected atom coordinates
     * for each group with the same chain, resn, and resi.
     *
     * @param {AtomSelectionSpec} sel
     * @param {LabelSpec} style
     * @param {boolean} [byframe=false] - If true, create labels for each already loaded frame.
     * @return {Label[]} The labels created.
     */
    public addResLabels(sel: AtomSelectionSpec, style: LabelSpec, byframe: boolean = false) {
        let viewer = this.viewer;
        var created_labels = [];
        var helper = function (model, framenum?) {
            var atoms = model.selectedAtoms(sel, atoms);
            var bylabel = {};
            //collect by chain:resn:resi
            for (var i = 0; i < atoms.length; i++) {
                var a = atoms[i];
                var c = a.chain;
                var resn = a.resn;
                var resi = a.resi;
                var label = resn + '' + resi;
                if (!bylabel[c]) bylabel[c] = {};
                if (!bylabel[c][label]) bylabel[c][label] = [];
                bylabel[c][label].push(a);
            }

            //now compute centers of mass
            for (let c in bylabel) {
                if (bylabel.hasOwnProperty(c)) {
                    var labels = bylabel[c];
                    for (let label in labels) {
                        if (labels.hasOwnProperty(label)) {
                            let atoms = labels[label];
                            let sum = new Vector3(0, 0, 0);
                            for (let i = 0; i < atoms.length; i++) {
                                let a = atoms[i];
                                sum.x += a.x;
                                sum.y += a.y;
                                sum.z += a.z;
                            }
                            sum.divideScalar(atoms.length);
                            // Labels retain their style for later updates and
                            // scene snapshots, so each residue needs its own.
                            let mystyle = deepCopy(style);
                            mystyle.position = sum;
                            mystyle.frame = framenum;
                            let l = viewer.addLabel(label, mystyle, undefined, true);
                            created_labels.push(l);
                        }
                    }
                }
            }
        };

        if (byframe) {
            var n = this.getNumFrames();
            let savedatoms = this.atoms;
            for (let i = 0; i < n; i++) {
                if (this.frames[i]) {
                    this.atoms = this.frames[i];
                    helper(this, i);
                }
            }
            this.atoms = savedatoms;
        } else {
            helper(this);
        }
        return created_labels;
    };


    //recurse over the current atoms to establish a depth first order
    private setupDFS() {
        this.atomdfs = [];
        var self = this;
        var visited = new Int8Array(this.atoms.length);
        visited.fill(0);

        var search = function (i, prev, component) {
            //add i to component and recursive explore connected atoms
            component.push([i, prev]);
            var atom = self.atoms[i];
            visited[i] = 1;
            for (var b = 0; b < atom.bonds.length; b++) {
                var nexti = atom.bonds[b];
                if (self.atoms[nexti] && !visited[nexti]) {
                    search(nexti, i, component);
                }
            }
        };

        for (var i = 0; i < this.atoms.length; i++) {
            var atom = this.atoms[i];
            if (atom && !visited[i]) {
                var component = [];
                search(i, -1, component);
                this.atomdfs.push(component);
            }
        }
    };

    /**
    * Set coordinates from remote trajectory file.
    * Superseded responses are ignored and their promises resolve.
    * @param {string} url - contains the url where mdsrv has been hosted
    * @param {string} path - contains the path of the file (<root>/filename)
    * @return {Promise}
    */
    public setCoordinatesFromURL(url: string, path: string) {
        const request = ++this.frameRequest;
        this.frames = [];
        const frames = this.frames;
        const atoms = this.atoms;
        const atomCount = atoms.length;
        const isCurrent = () => request === this.frameRequest && this.frames === frames &&
            this.atoms === atoms && atoms.length === atomCount && frames.length === 0;
        var self = this;
        if (this.box) this.setupDFS();
        if (!url.startsWith('http'))
            url = 'http://' + url;
        return get(url + "/traj/numframes/" + path).then(function (response: string) {
            if (!isCurrent()) return;
            const numFrames = parseInt(response, 10);
            if (!isNaN(numFrames)) {
                frames.push(atoms);
                frames.numFrames = numFrames;
                frames.url = url;
                frames.path = path;
                return self.setFrame(0);
            }
        }, function (error) {
            if (isCurrent()) return Promise.reject(error);
        });
    };


    /**
    * Replace trajectory frames with coordinates for the existing atoms and select
    * the first frame. Load topology first: every frame must have the same atom count
    * and order as the current model. Atom identity, bonds, and styles are reused;
    * this method does not infer a new topology from the coordinates.
    * Invalid or unsupported input returns an empty array without changing the existing atoms or frames.
    * Parsing and validation failures log a warning.
    * @param {string|ArrayBuffer|number[][][]} str - trajectory file data or coordinates with shape frames x atoms x 3
    * @param {string} format - contains the format of the file (mdcrd, inpcrd, pdb, netcdf, or array).  Arrays should be TxNx3 where T is the number of timesteps and N the number of atoms.
    * @return {AtomSpec[][]} Loaded frames, or an empty array when no coordinates were loaded.
      @example
         let m = viewer.addModel()  //create an empty model
         m.addAtoms([{x:0,y:0,z:0,elem:'C'},{x:2,y:0,z:0,elem:'C'}]) //provide a list of dictionaries representing the atoms
         viewer.setStyle({'sphere':{}})
         m.setCoordinates([[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], [[0.0, 0.0, 0.0], [2.8888888359069824, 0.0, 0.0]], [[0.0, 0.0, 0.0], [3.777777671813965, 0.0, 0.0]], [[0.0, 0.0, 0.0], [4.666666507720947, 0.0, 0.0]], [[0.0, 0.0, 0.0], [5.55555534362793, 0.0, 0.0]], [[0.0, 0.0, 0.0], [6.44444465637207, 0.0, 0.0]], [[0.0, 0.0, 0.0], [7.333333492279053, 0.0, 0.0]], [[0.0, 0.0, 0.0], [8.222222328186035, 0.0, 0.0]], [[0.0, 0.0, 0.0], [9.11111068725586, 0.0, 0.0]], [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]],'array');
         viewer.animate({loop: "forward",reps: 1});
         viewer.zoomTo();
         viewer.zoom(0.5);
         viewer.render();
    */

    public setCoordinates(str: string | ArrayBuffer | number[][][], format: string) {
        format = format || "";
        if (!str)
            return []; // leave an empty model

        if (/\.gz$/.test(format)) {
            // unzip gzipped files
            format = format.replace(/\.gz$/, '');
            try {
                str = inflateString(str as string | ArrayBuffer)
            } catch (err) {
                console.warn("setCoordinates: Unable to decompress trajectory data.", err);
                return [];
            }
        }
        var supportedFormats = { "mdcrd": "", "inpcrd": "", "pdb": "", "netcdf": "", "array": "" };
        if (supportedFormats.hasOwnProperty(format)) {
            const invalid = (message: string): AtomSpec[][] => {
                console.warn("setCoordinates: " + message);
                return [];
            };
            const atomCount = this.atoms.length;
            if (atomCount === 0) {
                return invalid("Cannot set coordinates on a model with no atoms.");
            }
            if (format === "array" || Array.isArray(str)) {
                if (!Array.isArray(str)) {
                    return invalid("Array coordinates must have shape frames x atoms x 3.");
                }
                for (const frame of str) {
                    if (!Array.isArray(frame) || frame.length !== atomCount) {
                        return invalid(`Each trajectory frame must contain ${atomCount} atoms.`);
                    }
                    for (const point of frame) {
                        if (!Array.isArray(point) || point.length !== 3 ||
                            !Number.isFinite(point[0]) || !Number.isFinite(point[1]) || !Number.isFinite(point[2])) {
                            return invalid("Each atom must have three finite numeric coordinates.");
                        }
                    }
                }
            }
            let values: number[];
            try {
                values = GLModel.parseCrd(str, format);
            } catch (err) {
                return invalid("Unable to parse trajectory data: " + String(err));
            }
            if (values.length === 0 || values.length % (3 * atomCount) !== 0) {
                return invalid(`Trajectory must contain complete frames of ${atomCount} atoms.`);
            }
            for (const value of values) {
                if (!Number.isFinite(value)) {
                    return invalid("Trajectory coordinates must be finite numbers.");
                }
            }
            const frames: AtomSpec[][] = [];
            var count = 0;
            while (count < values.length) {
                var temp = [];
                for (var i = 0; i < atomCount; i++) {
                    var newAtom = {};
                    for (var k in this.atoms[i]) {
                        newAtom[k] = this.atoms[i][k];
                    }
                    temp[i] = newAtom;
                    temp[i].x = values[count++];
                    temp[i].y = values[count++];
                    temp[i].z = values[count++];
                }

                frames.push(temp);
            }
            this.frameRequest++;
            this.frames = frames;
            this.atoms = frames[0];
            this.molObj = null;
            return this.frames;
        }
        return [];
    };

    /**
     * add atomSpecs to validAtomSelectionSpecs
     * @deprecated
     * @param {Array} customAtomSpecs - array of strings that can be used as atomSelectionSpecs
     * this is to prevent the 'Unknown Selector x' message on the console for the strings passed.
     * These messages are no longer generated as, in theory, typescript will catch problems at compile time.
     * In practice, there may still be issues at run-time but we don't check for them...
     *
     * What we should do is use something like https://github.com/woutervh-/typescript-is to do runtime
     * type checking, but it currently doesn't work with our types...
     */

    public addAtomSpecs(customAtomSpecs) {

    };

    static parseCrd(data, format: string) {
        var values = []; // this will contain the all the float values in the
        // file.
        var counter = 0;
        if (format == "pdb") {
            var index = data.indexOf("\nATOM");
            while (index != -1) {
                while (data.slice(index, index + 5) == "\nATOM" ||
                    data.slice(index, index + 7) == "\nHETATM") {
                    values[counter++] = parseFloat(data.slice(index + 31,
                        index + 39));
                    values[counter++] = parseFloat(data.slice(index + 39,
                        index + 47));
                    values[counter++] = parseFloat(data.slice(index + 47,
                        index + 55));
                    index = data.indexOf("\n", index + 54);
                    if (data.slice(index, index + 4) == "\nTER")
                        index = data.indexOf("\n", index + 5);
                }
                index = data.indexOf("\nATOM", index);
            }

        } else if (format == "netcdf") {
            var reader = new NetCDFReader(data);
            values = [].concat.apply([], reader.getDataVariable('coordinates'));

        } else if (format == "array" || Array.isArray(data)) {
            return data.flat(2);
        } else {
            let index = data.indexOf("\n"); // remove the first line containing title
            if (format == 'inpcrd') {
                index = data.indexOf("\n", index + 1); //remove second line w/#atoms
            }

            data = data.slice(index + 1);
            values = data.match(/\S+/g).map(parseFloat);
        }
        return values;
    };

    static parseMolData(data?: string | ArrayBuffer | Uint8Array, format: string = "", options?: ParserOptionsSpec) {
        if (!data)
            return []; //leave an empty model

        // PSE handles both outer compression and PyMOL's internal compressed pickle.
        if (isPSEFormat(format)) {
            format = 'pse';
        } else if (/\.gz$/.test(format)) {
            //unzip gzipped files
            format = format.replace(/\.gz$/, '');
            try {
                if (format.match(/bcif/i)) {
                    data = inflateString(data, false);
                } else {
                    data = inflateString(data);
                }
            } catch (err) {
                console.log(err);
            }
        }

        if (typeof (Parsers[format]) == "undefined") {
            // let someone provide a file name and get format from extension
            format = format.split('.').pop();
            if (typeof (Parsers[format]) == "undefined") {
                console.log("Unknown format: " + format);
                // try to guess correct format from data contents
                if (data instanceof Uint8Array) {
                    format = "bcif"; //mmtf deprecated so go with bcif
                } else if ((data as string).match(/^@<TRIPOS>MOLECULE/gm)) {
                    format = "mol2";
                } else if ((data as string).match(/^data_/gm) && (data as string).match(/^loop_/gm)) {
                    format = "cif";
                } else if ((data as string).match(/^HETATM/gm) || (data as string).match(/^ATOM/gm)) {
                    format = "pdb";
                } else if ((data as string).match(/ITEM: TIMESTEP/gm)) {
                    format = "lammpstrj";
                } else if ((data as string).match(/^.*\n.*\n.\s*(\d+)\s+(\d+)/gm)) {
                    format = "sdf"; // could look at line 3
                } else if ((data as string).match(/^%VERSION\s+VERSION_STAMP/gm)) {
                    format = "prmtop";
                } else {
                    format = "xyz";
                }
                console.log("Best guess: " + format);
            }
        }
        var parse = Parsers[format];
        var parsedAtoms = parse((data as string), options);

        return parsedAtoms;
    };

}

/** Atom style specification */
export interface AtomStyleSpec {
    /** draw bonds as lines */
    line?: LineStyleSpec;
    /** draw atoms as crossed lines (aka stars) */
    cross?: CrossStyleSpec;
    /** draw bonds as capped cylinders */
    stick?: StickStyleSpec;
    /** draw atoms as spheres */
    sphere?: SphereStyleSpec;
    /** draw cartoon representation of secondary structure */
    cartoon?: CartoonStyleSpec;
    /** invisible style for click handling only */
    clicksphere?: ClickSphereStyleSpec;
};

/** Line style specification
 */
export interface LineStyleSpec {
    /** do not show line */
    hidden?: boolean;
    /** *deprecated due to vanishing browser support*  */
    linewidth?: number;
    /** colorscheme to use on atoms; overrides color */
    colorscheme?: ColorschemeSpec;
    /** fixed coloring */
    color?: ColorSpec;
    /** Function receiving an atom and returning its color; used when colorscheme is not set. */
    colorfunc?: Function;
    /** opacity (zero to one), must be the same for all atoms in a model */
    opacity?: number;
    /** wireframe style */
    wireframe?: boolean;

}

/** Cross style specification
 */
export interface CrossStyleSpec {
    /** do not show line */
    hidden?: boolean;
    /** *deprecated due to vanishing browser support*  */
    linewidth?: number;
    /** radius of cross */
    radius?: number;
    /** scale VDW radius by specified amount */
    scale?: number;
    /** colorscheme to use on atoms; overrides color */
    colorscheme?: ColorschemeSpec;
    /** fixed coloring */
    color?: ColorSpec;
    /** Function receiving an atom and returning its color; used when colorscheme is not set. */
    colorfunc?: Function;
    /** opacity (zero to one), must be the same for all atoms in a model */
    opacity?: number;
}

/** Dashed Bond style specification
 */
export interface DashedBondSpec {
    /** length of dash (default 0.1) */
    dashLength?: number;
    /** length of gap (default 0.25) */
    gapLength?: number;
    /** Color for the solid portion of aromatic bonds (default: atom color) */
    solidColor?: ColorSpec;
    /** Color for the dashed portion of aromatic bonds (default: atom color) */
    dashedColor?: ColorSpec;
}

/** Stick (cylinder) style specification
 * @example
 * const atoms = Array.from({length: 6}, (_, i) => ({
 *     elem: 'C', x: 1.4 * Math.cos(i * Math.PI / 3),
 *     y: 1.4 * Math.sin(i * Math.PI / 3), z: 0,
 *     bonds: [(i + 5) % 6, (i + 1) % 6], bondOrder: [4, 4]
 * }));
 * viewer.addModel().addAtoms(atoms);
 * viewer.setStyle({}, {stick: {radius: 0.2, aromaticStyle: 'inset', color: 'cyan'}});
 * viewer.zoomTo();
 * viewer.render();
 */
export interface StickStyleSpec {
    /** do not show sticks */
    hidden?: boolean;
    /** radius of stick */
    radius?: number;
    /** radius scaling factor for drawing double bonds (default 0.4) */
    doubleBondScaling?: number;
    /** radius scaling factor for drawing triple bonds (default 0.25) */
    tripleBondScaling?: number;
    /** dashed bond properties */
    dashedBondConfig?: DashedBondSpec;
    /** draw all bonds as dashed bonds */
    dashedBonds?: boolean;
    /** draw all bonds as single bonds */
    singleBonds?: boolean;
    /** colorscheme to use on atoms; overrides color */
    colorscheme?: ColorschemeSpec;
    /** fixed coloring */
    color?: ColorSpec;
    /** Function receiving an atom and returning its color; used when colorscheme is not set. */
    colorfunc?: Function;
    /** opacity (zero to one), must be the same for all atoms in a model */
    opacity?: number;
    /** display nonbonded atoms as spheres */
    showNonBonded?: boolean;
    /** Style for rendering aromatic (bond order 4) bonds.
     *  "dashed" = one solid + one dashed bond (default)
     *  "inset" = full-radius bond on the atom centers plus thinner dashes inside the ring.
     *  By default, two dashes occupy 24–44% and 56–76% of the bond length;
     *  dashedBondConfig can override their lengths, spacing, and colors.
     *  "circle" = single bond + circle/torus inside the aromatic ring */
    aromaticStyle?: "dashed" | "inset" | "circle";
}


/** Sphere (spacefill) style specification
 */
export interface SphereStyleSpec {
    /** do not show spheres */
    hidden?: boolean;
    /** fixed radius of sphere */
    radius?: number;
    /** scale VDW radius by specified amount */
    scale?: number;
    /** colorscheme to use on atoms; overrides color */
    colorscheme?: ColorschemeSpec;
    /** fixed coloring */
    color?: ColorSpec;
    /** Function receiving an atom and returning its color; used when colorscheme is not set. */
    colorfunc?: Function;
    /** Opacity from zero to one. Sphere imposters support different values per atom;
     * other rendering paths require one value for all sphere-styled atoms in the model. */
    opacity?: number;
}

/** Invisible click sphere style specification.  This lets you set
 * larger (or smaller) click targets on atoms than the default radii or
 * have clickable atoms even if they aren't being rendered visibly.
 */
export interface ClickSphereStyleSpec {
    /** do not add this invisible sphere to the atom's picking geometry */
    hidden?: boolean;
    /** fixed radius of sphere */
    radius?: number;
    /** scale VDW radius by specified amount */
    scale?: number;
}

/** Style override for one entry in an atom's bonds array. Atom line or stick
 * styles must also be enabled for the corresponding representation to appear. */
export interface BondStyle {
    /** Draw this bond with line geometry when true, or stick geometry otherwise. */
    iswire?: boolean;
    /** Render a multiple bond as a single bond without changing its bond order. */
    singleBond?: boolean;
    /** Override stick radius in angstroms. */
    radius?: number;
    /** Color of the half adjacent to the atom holding this bond style. */
    color1?: ColorSpec;
    /** Color of the half adjacent to the bonded atom. */
    color2?: ColorSpec;
    /** Override which side of a fractional bond (e.g. aromatic 1.5) gets the dashed line.
     *  true = dashed on +v side, false = dashed on -v side.
     *  When absent, automatically determined via ring detection. */
    dashedBondFlip?: boolean;
    /** Override dashed bond colors for this specific bond */
    dashedBondConfig?: DashedBondSpec;
}
