//a molecular viewer based on GLMol

import type { StateManager } from "./ui/state";
import { viewers as autoloadViewers } from "./autoload";
import { encodeGLB } from './GLB';
import { decode, encode, toRGBA8 } from 'upng-js';
import { AtomStyleSpec, GLModel, LineStyleSpec } from "./GLModel";
import { ArrowSpec, BoxSpec, CurveSpec, CustomShapeSpec, CylinderSpec, GLShape, IsoSurfaceSpec, LineSpec, ShapeSpec, SphereSpec, splitMesh } from "./GLShape";
import { getGradient, Gradient } from "./Gradient";
import { Label, LabelSpec } from "./Label";
import { ProteinSurface, SurfaceType, syncSurface } from "./ProteinSurface4";
import { VolumeData } from "./VolumeData";
import { GLVolumetricRender, VolumetricRendererSpec } from "./VolumetricRender";
import { Camera, Coloring, Fog, FrontSide, Geometry, Light, Line, LineBasicMaterial, Material, Mesh, MeshDoubleLambertMaterial, MeshLambertMaterial, Object3D, Projector, Raycaster, Renderer, Scene } from "./WebGL";
import type { TransparencyMode } from "./WebGL/Renderer";
export type { TransparencyMode } from "./WebGL/Renderer";
import { Matrix3, Matrix4, Quaternion, Vector3, XYZ } from "./WebGL/math";
import { CC, ColorschemeSpec, ColorSpec, elementColors } from "./colors";
import { AtomSelectionSpec, AtomSpec } from "./specs";
import { adjustVolumeStyle, extend, getColorFromStyle, getElement, getExtent, getPropertyRange, isEmptyObject, makeFunction, mergeGeos, PausableTimer } from "./utilities";
import { encodeSceneValue, decodeSceneValue, snapshotGeometry, restoreGeometry } from './SceneState';
import { isPSEFormat } from './parsers/formats';
import { PSE } from './parsers/PSE';
import { pymolCamera, pymolDistanceRadius, pymolDistanceSegments } from './parsers/utils/pymolScene';
import { assertNever, resolveLegacyDragBinding, resolveMouseControls } from './MouseControls';
import type { MouseClippingAction, MouseControlConfig, ResolvedMouseControls } from './MouseControls';
import { resolveDragMotion, resolveWheelMotion } from './MouseControlInput';
import type { DragMotion, MouseDragInput, WheelMotion } from './MouseControlInput';
export type { MouseControlConfig, MouseControlSpec, MouseControlPreset, MouseButton, MouseModifier,
    MouseDragAction, MouseWheelAction, MouseDragBinding, MouseWheelBinding } from './MouseControls';

export const CONTEXTS_PER_VIEWPORT = 16;

/** @ignore */
interface MouseSlabState {
    near: number;
    far: number;
}

/** @ignore */
interface MouseZoomState {
    readonly zoom: number;
    readonly slab: MouseSlabState;
}

/** @ignore */
interface MouseDragStart extends MouseZoomState {
    readonly x: number;
    readonly y: number;
    readonly button: number | undefined;
    readonly touchDistance: number;
    readonly rotation: Quaternion;
    readonly modelPosition: Vector3;
}

/** @ignore */
interface MouseCoordinates {
    x: number;
    y: number;
    canvasLeft: number;
    canvasTop: number;
    viewportX: number;
    viewportY: number;
    viewportWidth: number;
    viewportHeight: number;
}

interface SurfObj {
    geo: Geometry;
    mat: Material;
    done: Boolean;
    finished: Boolean;
    lastGL?: any;
    lastGLMaterial?: Material;
    symmetries?: any[];
    style?: SurfaceStyleSpec;
}

/**
 * A surface.
 *
 * @class
*/
class Surface extends Array<SurfObj> {
    style?: SurfaceStyleSpec;
    atomsel?: AtomSelectionSpec;
    allsel?: AtomSelectionSpec;
    focus?: AtomSelectionSpec;

    constructor(items: SurfObj[]) {
        super(...items); // spread the array elements into the Array constructor
    }
    /**
     * Returns list of rotational/translational matrices if there is BIOMT data
     * Otherwise returns a list of just the ID matrix
     *
     * @return {Array<Matrix4>}
     *
     */
    public getSymmetries() {
        //we assume all sub-objects have same symmetries
        if (this.length == 0) return [];
        let obj = this[0];
        if (typeof (obj.symmetries) == 'undefined') {
            this.setSymmetries([new Matrix4()]);
        }
        return obj.symmetries;
    };

    /**
     * Sets symmetries based on specified matrices in list
     *
     * @param {Array<Matrix4>} list
     *
     */
    public setSymmetries(syms) {
        if (typeof (syms) == "undefined") { //delete sym data
            syms = [new Matrix4()];
        }
        for (let obj of this) {
            obj.symmetries = syms;
            obj.finished = false; //trigger redraw
        }
    };
}

/**
 * WebGL-based molecular viewer. Create one with {@link createViewer} inside a
 * container with a nonzero width and height. Load molecular data with
 * {@link GLViewer#addModel}, select atoms with {@link AtomSelectionSpec}, and
 * style them with {@link AtomStyleSpec}. Call {@link GLViewer#render} after
 * changing models or styles. Call {@link GLViewer#destroy} when finished.
 *
 * @class
*/
export class GLViewer {
    /** Optional controls, installed by the separate 3Dmol.ui bundle. */
    public ui?: StateManager;

    // private class variables
    private static readonly canvasOwners = new WeakMap<HTMLCanvasElement, { viewers: Set<GLViewer>; owned: boolean }>();
    private destroyed = false;
    private interactiveFrame?: number;
    private interactiveFrameWindow?: Window;
    private interactiveMatricesDirty = false;
    private readonly onInteractiveFrame = () => {
        this.interactiveFrame = undefined;
        this.interactiveFrameWindow = undefined;
        this.show();
    };
    private eventBody?: HTMLElement;
    private eventWindow?: Window;
    private static numWorkers = 4; // number of threads for surface generation
    private static maxVolume = 64000; // how much to break up surface calculations

    private callback: any;
    private defaultcolors: any;
    private config: ViewerSpec;
    private nomouse = false;
    private readonly mouseControls: ResolvedMouseControls;
    private readonly mouseDragInput: MouseDragInput = {
        dx: 0, dy: 0, pixelDx: 0, pixelDy: 0, startX: 0, startY: 0, x: 0, y: 0
    };
    private readonly mouseDragMotion: DragMotion = {
        action: 'none', dx: 0, dy: 0, amount: 0, angle: 0, resetZoomAndRotation: false
    };
    private readonly mouseWheelMotion: WheelMotion = { action: 'none', amount: 0, angle: 0 };
    private bgColor: any;
    private camerax: number;
    private _viewer: GLViewer;
    private glDOM: HTMLCanvasElement | null = null;
    // Keep listener identities stable across container moves and canvas replacements.
    private readonly onContextLost: EventListener = this._handleLostContext.bind(this);
    private readonly onMouseDown: EventListener = this._handleMouseDown.bind(this);
    private readonly onMouseScroll: EventListener = this._handleMouseScroll.bind(this);
    private readonly onMouseMove: EventListener = this._handleMouseMove.bind(this);
    private readonly onContextMenu: EventListener = this._handleContextMenu.bind(this);
    private readonly onMouseUp: EventListener = this._handleMouseUp.bind(this);
    private readonly onWindowResize: EventListener = () => { this.resize(); };

    private models: GLModel[] = []; // atomistic molecular models
    private surfaces: Record<number, Surface> = {};
    private surfaceJobs?: Map<Surface, Set<() => void>>;
    private pendingSurfaceMaterials = new Set<Material>();
    private retiringSurfaceMaterials?: Set<Material>;
    private shapes = []; // Generic shapes
    private labels: Label[] = [];
    private clickables = []; //things you can click on
    private hoverables = []; //things you can hover over
    private contextMenuEnabledObjects = []; // atoms and shapes with context menu
    private current_hover: any = null;
    private hoverDuration = 500;
    private longTouchDuration = 1000;
    private viewer_frame = 0;
    private WIDTH: number;
    private HEIGHT: number;
    private viewChangeCallback: any = null;
    private stateChangeCallback: any = null;
    private readonly stateChangeListeners = new Set<() => void>();
    private bgAlpha = 1;

    private NEAR = 1;
    private FAR = 800;
    private CAMERA_Z = 150;
    private fov = 20;

    private linkedViewers = [];
    private linkedFrom = new Set<GLViewer>();
    private renderer: Renderer | null = null;

    private row: number;
    private col: number;
    private cols: number;
    private rows: number;
    private viewers: any;
    private control_all = false;

    private ASPECT: any;
    private camera: Camera;
    private lookingAt: Vector3;

    private raycaster: Raycaster;
    private projector: Projector;

    private scene: any = null;
    private rotationGroup: any = null; // which contains modelGroup
    private modelGroup: any = null;

    private fogStart = 0.4;
    private fogEnd = 1.0;
    private slabNear = -50; // relative to the center of rotationGroup
    private slabFar = 50;

    public container: HTMLElement | null;

    static readonly surfaceTypeMap = {
        "VDW": SurfaceType.VDW,
        "MS": SurfaceType.MS,
        "SAS": SurfaceType.SAS,
        "SES": SurfaceType.SES
    };

    private dq = new Quaternion(0, 0, 0, 1);
    private animated = 0;
    private animationTimers = new Set<PausableTimer>();
    private motionTimers = new Set<ReturnType<typeof setTimeout>>();
    private captureCancellations = new Set<() => void>();
    private isDragging = false;
    private dragStart: MouseDragStart | null = null;
    private touchHold = false;

    private hoverTimeout: any;
    private longTouchTimeout: any;

    private divwatcher?: ResizeObserver;
    private intwatcher?: IntersectionObserver;
    private removalObserver?: MutationObserver;
    private removalTimeout?: ReturnType<typeof setTimeout>;
    private checkContainerRemoval?: () => void;
    private spinInterval: any;


    private getWidth() {
        let div = this.container;
        //offsetwidth accounts for scaling
        let w = div.offsetWidth;
        if (w == 0 && div.style.display === 'none') {
            let oldpos = div.style.position;
            let oldvis = div.style.visibility;
            div.style.display = 'block';
            div.style.visibility = 'hidden';
            div.style.position = 'absolute';
            w = div.offsetWidth;
            div.style.display = 'none';
            div.style.visibility = oldvis;
            div.style.position = oldpos;
        }
        return w;
    };

    private getHeight() {
        let div = this.container;
        let h = div.offsetHeight;
        if (h == 0 && div.style.display === 'none') {
            let oldpos = div.style.position;
            let oldvis = div.style.visibility;
            div.style.display = 'block';
            div.style.visibility = 'hidden';
            div.style.position = 'absolute';
            h = div.offsetHeight;
            div.style.display = 'none';
            div.style.visibility = oldvis;
            div.style.position = oldpos;
        }
        return h;
    };

    private setupRenderer() {
        const transparencyMode = this.config.transparencyMode ?? this.renderer?.getTransparencyMode?.() ?? 'single';
        const depthPeelLayers = this.config.depthPeelLayers !== undefined ? this.config.depthPeelLayers : this.renderer?.getDepthPeelLayers?.() ?? 2;
        const ownPasses = this.renderer?.ownPasses;
        this.renderer?.dispose();
        let rendopt = {
            ...this.config,
            transparencyMode,
            depthPeelLayers,
            preserveDrawingBuffer: true, //so we can export images
            premultipliedAlpha: true, /* every transparency mode leaves premultiplied colour on the canvas */
            //cannot initialize with zero size - render will start out lost
            containerWidth: this.WIDTH,
            containerHeight: this.HEIGHT
        };
        this.renderer = new Renderer(rendopt);
        if (ownPasses) this.renderer.ownPasses = ownPasses; // still registered after a lost context
        this.renderer.domElement.style.width = "100%";
        this.renderer.domElement.style.height = "100%";
        this.renderer.domElement.style.padding = "0";
        this.renderer.domElement.style.position = "absolute"; //TODO: get rid of this
        this.renderer.domElement.style.top = "0px";
        this.renderer.domElement.style.left = "0px";
        this.renderer.domElement.style.zIndex = "0";
    }

    private initializeScene() {

        this.scene = new Scene();
        this.scene.fog = new Fog(this.bgColor, 100, 200);

        this.modelGroup = new Object3D();
        this.rotationGroup = new Object3D();
        this.rotationGroup.useQuaternion = true;
        this.rotationGroup.quaternion = new Quaternion(0, 0, 0, 1);
        this.rotationGroup.add(this.modelGroup);

        this.scene.add(this.rotationGroup);

        // setup lights
        var directionalLight = new Light(0xFFFFFF);
        directionalLight.position = new Vector3(0.2, 0.2, 1)
            .normalize();
        directionalLight.intensity = 1.0;
        this.scene.add(directionalLight);
    };

    private _handleLostContext(event) {
        if (this.destroyed) return;

        //when contexts go missing, try to regenerate any that are visible on screen
        //but no more than CONTEXTS_PER_VIEWPORT (if this is set higher than the
        //browser limit there will be an infinity loop of refreshing contexts of
        //too many are on screen)
        const isVisible = function (cont) {
            const rect = cont.getBoundingClientRect();
            return !(
                rect.right < 0 ||
                rect.bottom < 0 ||
                rect.top > (window.innerHeight || document.documentElement.clientHeight) ||
                rect.left > (window.innerWidth || document.documentElement.clientWidth)
            );
        };

        if (isVisible(this.container)) {
            let restored = 0;
            for (let c of document.getElementsByTagName('canvas')) {
                if (isVisible(c) && (c as any)._3dmol_viewer != undefined) {
                    (c as any)._3dmol_viewer.resize();
                    restored += 1;
                    if (restored >= CONTEXTS_PER_VIEWPORT) break;
                }
            }
        }
    }

    private initContainer(element) {
        this.container = element;
        this.WIDTH = this.getWidth();
        this.HEIGHT = this.getHeight();
        this.ASPECT = this.renderer.getAspect(this.WIDTH, this.HEIGHT);
        this.renderer.setSize(this.WIDTH, this.HEIGHT);
        this.container.append(this.renderer.domElement);
        if (this.glDOM && this.glDOM !== this.renderer.domElement) this.detachCanvas();
        this.glDOM = this.renderer.domElement;
        let owners = GLViewer.canvasOwners.get(this.glDOM);
        if (!owners) {
            owners = { viewers: new Set(), owned: !this.config.canvas || !!this.config.viewers };
            GLViewer.canvasOwners.set(this.glDOM, owners);
        }
        owners.viewers.add(this);

        (this.glDOM as any)._3dmol_viewer = this;
        this.glDOM.addEventListener("webglcontextlost", this.onContextLost);

        if (!this.nomouse) {
            // user can request that the mouse handlers not be installed
            this.glDOM.addEventListener('mousedown', this.onMouseDown, { passive: false });
            this.glDOM.addEventListener('touchstart', this.onMouseDown, { passive: false });
            this.glDOM.addEventListener('wheel', this.onMouseScroll, { passive: false });
            this.glDOM.addEventListener('mousemove', this.onMouseMove, { passive: false });
            this.glDOM.addEventListener('touchmove', this.onMouseMove, { passive: false });
            this.glDOM.addEventListener("contextmenu", this.onContextMenu, { passive: false });
        }

    };

    private detachCanvas() {
        const canvas = this.glDOM;
        if (!canvas) return undefined;
        canvas.removeEventListener('webglcontextlost', this.onContextLost);
        canvas.removeEventListener('mousedown', this.onMouseDown);
        canvas.removeEventListener('touchstart', this.onMouseDown);
        canvas.removeEventListener('wheel', this.onMouseScroll);
        canvas.removeEventListener('mousemove', this.onMouseMove);
        canvas.removeEventListener('touchmove', this.onMouseMove);
        canvas.removeEventListener('contextmenu', this.onContextMenu);
        const owners = GLViewer.canvasOwners.get(canvas);
        owners?.viewers.delete(this);
        const next = owners?.viewers.values().next().value;
        if ((canvas as any)._3dmol_viewer === this) {
            if (next) (canvas as any)._3dmol_viewer = next;
            else delete (canvas as any)._3dmol_viewer;
        }
        if (!owners?.viewers.size) GLViewer.canvasOwners.delete(canvas);
        this.glDOM = null;
        return { canvas, remove: !!owners?.owned && !owners.viewers.size };
    }

    private watchContainerRemoval() {
        this.removalObserver?.disconnect();
        this.removalObserver = undefined;
        clearTimeout(this.removalTimeout);
        this.removalTimeout = undefined;
        this.checkContainerRemoval = undefined;
        if (this.destroyed || this.config.autoDestroy === false) return;
        const container = this.container;
        const document = container.ownerDocument;
        const Observer = document.defaultView?.MutationObserver;
        if (!Observer) return;
        let wasConnected = container.isConnected;
        let ancestors: Node[] = [];
        let observingDetached = false;
        const check = (records: MutationRecord[] = []) => {
            if (this.destroyed || this.container !== container) return;
            const connected = container.isConnected;
            const next: Node[] = [];
            // Follow shadow hosts as well as ordinary parents, including closed roots.
            for (let node: Node = container; node; node = node.parentNode || (node as ShadowRoot).host) {
                if (node !== container) next.push(node);
            }
            if (!next.includes(document)) next.push(document);
            wasConnected = wasConnected || connected;
            // A first mount and removal can happen before delivery. Reconstruct parent links
            // backward: the records may also include mutations made after a subtree was detached.
            if (!wasConnected && records.length) {
                const parents = new Map<Node, Node | null>();
                for (let i = records.length - 1; i >= 0 && !wasConnected; i--) {
                    const record = records[i];
                    record.addedNodes.forEach(node => parents.set(node, null));
                    record.removedNodes.forEach(node => parents.set(node, record.target));
                    const seen = new Set<Node>();
                    for (let node: Node = container; node && !seen.has(node);) {
                        if (node.nodeType === 9) { wasConnected = true; break; }
                        seen.add(node);
                        node = parents.has(node) ? parents.get(node) : node.parentNode || (node as ShadowRoot).host;
                    }
                }
            }
            if (observingDetached !== !connected || next.length !== ancestors.length ||
                next.some((node, index) => node !== ancestors[index])) {
                this.removalObserver.disconnect();
                // Connected viewers need only their ancestor chain, not every page mutation.
                for (const node of next) this.removalObserver.observe(node, {
                    childList: true, subtree: node === document && !connected
                });
                ancestors = next;
                observingDetached = !connected;
            }
            if (connected) {
                clearTimeout(this.removalTimeout);
                this.removalTimeout = undefined;
            } else if (wasConnected && this.removalTimeout === undefined) {
                // Let synchronous and queued microtask moves finish before retiring the viewer.
                this.removalTimeout = setTimeout(() => {
                    this.removalTimeout = undefined;
                    if (this.destroyed || this.container !== container) return;
                    if (container.isConnected) check();
                    else this.destroy();
                }, 0);
            }
        };
        this.removalObserver = new Observer(check);
        this.checkContainerRemoval = check;
        check();
    }

    private decAnim() {
        //decrement the number of animations currently
        this.animated--;
        if (this.animated < 0) this.animated = 0;
    };

    private incAnim() {
        this.animated++;
    };

    private nextSurfID() {
        //compute the next highest surface id directly from surfaces
        //this is necessary to support linking of model data
        var max = 0;
        for (let i in this.surfaces) { // this is an object with possible holes
            if (!this.surfaces.hasOwnProperty(i)) continue;
            var val = parseInt(i);
            if (!isNaN(val)) {
                if (val > max)
                    max = val;
            }
        }
        return max + 1;
    };

    private setSlabAndFog() {

        let center = this.camera.position.z - this.rotationGroup.position.z;
        if (center < 1)
            center = 1;
        this.camera.near = center + this.slabNear;
        if (!this.camera.ortho && this.camera.near < 1)
            this.camera.near = 1;
        this.camera.far = center + this.slabFar;
        if (this.camera.near + 1 > this.camera.far)
            this.camera.far = this.camera.near + 1;

        this.camera.fov = this.fov;
        this.camera.right = center * Math.tan(Math.PI / 180 * this.fov);
        this.camera.left = -this.camera.right;
        this.camera.top = this.camera.right / this.ASPECT;
        this.camera.bottom = -this.camera.top;

        this.camera.updateProjectionMatrix();

        this.scene.fog.near = this.camera.near + this.fogStart * (this.camera.far - this.camera.near);
        this.scene.fog.far = this.camera.near + this.fogEnd * (this.camera.far - this.camera.near);

        if (this.config.disableFog) {
            this.scene.fog.near = this.scene.fog.far;
        }
    };

    // Apply every input event's transforms, but draw only once per display frame.
    private requestInteractiveRender() {
        if (this.destroyed) return;
        // Linked/stereo viewers can handle the same input on a shared canvas.
        // Keep their existing synchronous propagation and event ordering.
        if (this.linkedViewers.length || this.linkedFrom.size) {
            this.show();
            return;
        }
        this.interactiveMatricesDirty = true;
        if (this.interactiveFrame === undefined) {
            this.interactiveFrameWindow = this.glDOM.ownerDocument.defaultView || window;
            this.interactiveFrame = this.interactiveFrameWindow.requestAnimationFrame(this.onInteractiveFrame);
        }
    }

    private cancelInteractiveRender() {
        if (this.interactiveFrame !== undefined) {
            this.interactiveFrameWindow.cancelAnimationFrame(this.interactiveFrame);
            this.interactiveFrame = undefined;
            this.interactiveFrameWindow = undefined;
        }
    }

    private flushInteractiveRender() {
        if (this.interactiveFrame !== undefined) this.show();
    }

    // Picking and coordinate conversions must see input that has not been drawn yet.
    private syncInteractiveMatrices() {
        if (!this.interactiveMatricesDirty || this.destroyed || !this.scene) return;
        this.setSlabAndFog();
        if (this.renderer.autoUpdateScene) this.scene.updateMatrixWorld();
        if (this.camera.parent === undefined) this.camera.updateMatrixWorld();
        this.camera.matrixWorldInverse.getInverse(this.camera.matrixWorld);
        this.interactiveMatricesDirty = false;
    }

    // display scene
    //if nolink is set/true, don't propagate changes to linked viewers
    private show(nolink?) {
        if (this.destroyed) return;
        this.cancelInteractiveRender();
        this.interactiveMatricesDirty = false;
        this.renderer.setViewport();
        if (!this.scene)
            return;
        //let time = new Date();
        this.setSlabAndFog();
        this.renderer.render(this.scene, this.camera);
        //console.log("rendered in " + (+new Date() - (time as any)) + "ms");

        //have any scene change trigger a callback
        if (this.viewChangeCallback) this.viewChangeCallback(this._viewer.getView());
        if (this.destroyed) return;

        if (!nolink && this.linkedViewers.length > 0) {
            var view = this._viewer.getView();
            for (var i = 0; i < this.linkedViewers.length; i++) {
                var other = this.linkedViewers[i];
                other.setView(view, true);
            }
        }
    };


    //regenerate the list of clickables
    //also updates hoverables
    private updateClickables() {
        this.clickables.length = 0;
        this.hoverables.length = 0;
        this.contextMenuEnabledObjects.length = 0;

        for (let i = 0, il = this.models.length; i < il; i++) {
            const model = this.models[i];
            if (!model) continue;
            const atoms = model.getInternalState().atoms;
            for (let j = 0, n = atoms.length; j < n; j++) {
                const atom = atoms[j];
                if (!atom) continue;
                // Match selectedAtoms({flag: true}), including its loose equality.
                if (atom.clickable == true) this.clickables.push(atom);
                if (atom.hoverable == true) this.hoverables.push(atom);
                if (atom.contextMenuEnabled == true) this.contextMenuEnabledObjects.push(atom);
            }
        }
        for (let i = 0, il = this.shapes.length; i < il; i++) {

            let shape = this.shapes[i];
            if (shape && shape.clickable) {
                this.clickables.push(shape);
            }
            if (shape && shape.hoverable) {
                this.hoverables.push(shape);
            }
            if (shape && shape.contextMenuEnabled) {
                this.contextMenuEnabledObjects.push(shape);
            }
        }
    };

    // Checks for selection intersects on mousedown
    private handleClickSelection(mouseX: number, mouseY: number, event) {
        let intersects = this.targetedObjects(mouseX, mouseY, this.clickables);
        // console.log('handleClickSelection', mouseX, mouseY, intersects);
        if (intersects.length) {
            var selected = intersects[0].clickable;
            if (selected.callback !== undefined) {
                if (typeof (selected.callback) != "function") {
                    selected.callback = makeFunction(selected.callback);
                }
                if (typeof (selected.callback) === "function") {
                    // Suppress click callbacks when context menu will be invoked.
                    // This only applies to clicks from "mouseup" events after right-click.
                    // Clicks from "touchend" after longtouch contextmenu are suppressed
                    // in _handleContextMenu.
                    const isContextMenu = this.dragStart?.button === 3
                        && this.contextMenuEnabledObjects.includes(selected)
                        && this.userContextMenuHandler;
                    if (!isContextMenu) {
                        selected.callback(selected, this._viewer, event, this.container, intersects);
                    }
                }
            }
        }
    };


    //return offset of container
    private canvasOffset() {
        let canvas = this.glDOM;
        let rect = canvas.getBoundingClientRect();
        let doc = canvas.ownerDocument;
        let docElem = doc.documentElement;
        let win = doc.defaultView;
        return {
            top: rect.top + win.pageYOffset - docElem.clientTop,
            left: rect.left + win.pageXOffset - docElem.clientLeft
        };
    };

    //set current_hover to sel (which can be null), calling appropraite callbacks
    private setHover(selected, event?, intersects?) {
        if (this.destroyed) return;
        
        if (selected && selected.hidden) {
            selected = null;
        }
        if (this.current_hover == selected) return;
    
        if (this.current_hover) {
            if (typeof (this.current_hover.unhover_callback) != "function") {
                this.current_hover.unhover_callback = makeFunction(this.current_hover.unhover_callback);
            }
            if (typeof (this.current_hover.unhover_callback) === "function") {
                this.current_hover.unhover_callback(this.current_hover, this._viewer, event, this.container, intersects);
                if (this.destroyed) return;
            }
        }
        this.current_hover = selected;

        if (selected && selected.hover_callback !== undefined) {
            if (typeof (selected.hover_callback) != "function") {
                selected.hover_callback = makeFunction(selected.hover_callback);
            }
            if (typeof (selected.hover_callback) === "function") {
                selected.hover_callback(selected, this._viewer, event, this.container, intersects);
            }
        }

    };

    //checks for selection intersects on hover
    private handleHoverSelection(mouseX, mouseY, event) {
        if (this.hoverables.length == 0) return;
        let intersects = this.targetedObjects(mouseX, mouseY, this.hoverables);
        if (intersects.length) {
            var selected = intersects[0].clickable;
            
            this.setHover(selected, event, intersects);
            if (!this.destroyed) this.current_hover = selected;
        }
        else {
            this.setHover(null);
        }
    };

    //sees if the mouse is still on the object that invoked a hover event and if not then the unhover callback is called
    private handleHoverContinue(mouseX: number, mouseY: number) {
        let intersects = this.targetedObjects(mouseX, mouseY, this.hoverables);
        if (intersects.length == 0 || intersects[0] === undefined) {
            this.setHover(null);
        }
        if (intersects[0] !== undefined && intersects[0].clickable !== this.current_hover) {
            this.setHover(null);
        }
    };

    /**
     * Determine if a positioned event is "close enough" to mouseStart to be considered a click.
     * With a mouse, the position should be exact, but allow a slight delta for a touch interface.
     * @param {Event} event
     * @param {{ allowTolerance, tolerance: number }} options
     */
    private closeEnoughForClick(event, { allowTolerance = event.targetTouches, tolerance = 5 } = {}) {
        const start = this.dragStart;
        if (!start) return false;
        const x = this.getX(event);
        const y = this.getY(event);
        if (allowTolerance) {
            const deltaX = Math.abs(x - start.x);
            const deltaY = Math.abs(y - start.y);
            return deltaX <= tolerance && deltaY <= tolerance;
        } else {
            return x === start.x && y === start.y;
        }
    }

    private calcTouchDistance(ev) { // distance between first two
        // fingers
        var xdiff = ev.targetTouches[0].pageX -
            ev.targetTouches[1].pageX;
        var ydiff = ev.targetTouches[0].pageY -
            ev.targetTouches[1].pageY;
        return Math.hypot(xdiff, ydiff);
    };

    //check targetTouches as well
    private getX(ev) {
        var x = ev.pageX;
        if (x == undefined) x = ev.pageX; //firefox
        if (ev.targetTouches &&
            ev.targetTouches[0]) {
            x = ev.targetTouches[0].pageX;
        }
        else if (ev.changedTouches &&
            ev.changedTouches[0]) {
            x = ev.changedTouches[0].pageX;
        }
        return x;
    };

    private getY(ev) {
        var y = ev.pageY;
        if (y == undefined) y = ev.pageY;
        if (ev.targetTouches &&
            ev.targetTouches[0]) {
            y = ev.targetTouches[0].pageY;
        }
        else if (ev.changedTouches &&
            ev.changedTouches[0]) {
            y = ev.changedTouches[0].pageY;
        }
        return y;
    };

    //for grid viewers, return true if point is in this viewer
    private isInViewer(x: number, y: number) {
        if (this.viewers != undefined) {
            var width = this.WIDTH / this.cols;
            var height = this.HEIGHT / this.rows;
            var offset = this.canvasOffset();
            var relx = (x - offset.left);
            var rely = (y - offset.top);

            var r = this.rows - Math.floor(rely / height) - 1;
            var c = Math.floor(relx / width);

            if (r != this.row || c != this.col)
                return false;
        }
        return true;
    };

    //if the user has specify zoom limits, readjust to fit within them
    //also, make sure we don't go past CAMERA_Z
    private adjustZoomToLimits(z: number) {
        //a lower limit of 0 is at CAMERA_Z
        if (this.config.lowerZoomLimit && this.config.lowerZoomLimit > 0) {
            let lower = this.CAMERA_Z - this.config.lowerZoomLimit;
            if (z > lower) z = lower;
        }

        if (this.config.upperZoomLimit && this.config.upperZoomLimit > 0) {
            let upper = this.CAMERA_Z - this.config.upperZoomLimit;
            if (z < upper) z = upper;
        }

        if (z > this.CAMERA_Z - 1) {
            z = this.CAMERA_Z - 1; //avoid getting stuck
        }

        return z;
    };
    //interpolate between two normalized quaternions (t between 0 and 1)
    //https://en.wikipedia.org/wiki/Slerp
    private static slerp(v0: Quaternion, v1: Quaternion, t: number) {
        // Compute the cosine of the angle between the two vectors.
        //dot product
        if (t == 1) return v1.clone();
        else if (t == 0) return v0.clone();
        let dot = v0.x * v1.x + v0.y * v1.y + v0.z * v1.z + v0.w * v1.w;
        if (dot > 0.9995) {
            // If the inputs are too close for comfort, linearly interpolate
            // and normalize the result.
            let result = new Quaternion(
                v0.x + t * (v1.x - v0.x),
                v0.y + t * (v1.y - v0.y),
                v0.z + t * (v1.z - v0.z),
                v0.w + t * (v1.w - v0.w));

            result.normalize();
            return result;
        }

        // If the dot product is negative, the quaternions
        // have opposite handed-ness and slerp won't take
        // the shorted path. Fix by reversing one quaternion.
        if (dot < 0.0) {
            v1 = v1.clone().multiplyScalar(-1);
            dot = -dot;
        }

        if (dot > 1) dot = 1.0;
        else if (dot < -1) dot = -1.0;

        var theta_0 = Math.acos(dot);  // theta_0 = angle between input vectors
        var theta = theta_0 * t;    // theta = angle between v0 and result

        var v2 = v1.clone();
        v2.sub(v0.clone().multiplyScalar(dot));
        v2.normalize();              // { v0, v2 } is now an orthonormal basis

        var c = Math.cos(theta);
        var s = Math.sin(theta);
        var ret = new Quaternion(
            v0.x * c + v2.x * s,
            v0.y * c + v2.y * s,
            v0.z * c + v2.z * s,
            v0.w * c + v2.w * s
        );
        ret.normalize();
        return ret;
    };


    /* @param {Object} element HTML element within which to create viewer
     * @param {ViewerSpec} config Object containing optional configuration for the viewer
     */
    constructor(element, c: ViewerSpec = {}) {
        // Reject invalid bindings before allocating a renderer or installing listeners.
        this.mouseControls = resolveMouseControls(c.mouseControls);
        // set variables
        this.config = c;
        this.callback = this.config.callback;
        this.defaultcolors = this.config.defaultcolors;
        if (!this.defaultcolors)
            this.defaultcolors = elementColors.defaultColors;
        this.nomouse = Boolean(this.config.nomouse);
        this.bgColor = 0;
        this.config.backgroundColor = this.config.backgroundColor || "#ffffff";
        if (typeof (this.config.backgroundColor) != 'undefined') {
            this.bgColor = CC.color(this.config.backgroundColor).getHex();
        }
        this.config.backgroundAlpha = this.config.backgroundAlpha == undefined ? 1.0 : this.config.backgroundAlpha;
        this.bgAlpha = this.config.backgroundAlpha;

        this.camerax = 0;
        if (typeof (this.config.camerax) != 'undefined') {
            this.camerax = typeof (this.config.camerax) === 'string' ? parseFloat(this.config.camerax) : this.config.camerax;
        }
        this._viewer = this;
        this.container = element; //we expect container to be HTMLElement

        if (this.config.hoverDuration != undefined) {
            this.hoverDuration = this.config.hoverDuration;
        }
        if (this.config.antialias === undefined) this.config.antialias = true;
        if (this.config.cartoonQuality === undefined) this.config.cartoonQuality = 10;

        this.WIDTH = this.getWidth();
        this.HEIGHT = this.getHeight();

        this.setupRenderer();

        this.row = this.config.row == undefined ? 0 : this.config.row;
        this.col = this.config.col == undefined ? 0 : this.config.col;
        this.cols = this.config.cols;
        this.rows = this.config.rows;
        this.viewers = this.config.viewers;
        this.control_all = this.config.control_all;

        this.ASPECT = this.renderer.getAspect(this.WIDTH, this.HEIGHT);

        this.camera = new Camera(this.fov, this.ASPECT, this.NEAR, this.FAR, this.config.orthographic);
        this.camera.position = new Vector3(this.camerax, 0, this.CAMERA_Z);
        this.lookingAt = new Vector3();
        this.camera.lookAt(this.lookingAt);

        this.raycaster = new Raycaster(new Vector3(0, 0, 0), new Vector3(0, 0, 0));
        this.projector = new Projector();

        this.initializeScene();
        this.renderer.setClearColorHex(this.bgColor, this.config.backgroundAlpha);
        this.scene.fog.color = CC.color(this.bgColor);

        // this event is bound to the body element, not the container,
        // so no need to put it inside initContainer()
        this.eventBody = document.body;
        this.eventBody.addEventListener('mouseup', this.onMouseUp);
        this.eventBody.addEventListener('touchend', this.onMouseUp);

        this.initContainer(this.container);
        if (this.config.style) { //enable setting style in constructor
            this.setViewStyle(this.config as ViewStyle);
        }

        this.eventWindow = window;
        this.eventWindow.addEventListener("resize", this.onWindowResize);

        if (typeof (window.ResizeObserver) !== "undefined") {
            this.divwatcher = new window.ResizeObserver((entries) => {
                // Ignore entries queued for a container the viewer has left.
                if (!this.destroyed && entries.some(entry => entry.target === this.container)) {
                    this.resize();
                }
            });
            this.divwatcher.observe(this.container);
        }

        if (typeof (window.IntersectionObserver) !== "undefined") {
            //make sure a viewer that is becoming visible is alive
            this.intwatcher = new window.IntersectionObserver((entries) => {
                this.checkContainerRemoval?.();
                if (!this.destroyed && entries.some(entry => entry.target === this.container && entry.isIntersecting)) {
                    this.resize();
                }
            });
            this.intwatcher.observe(this.container);
        }

        this.watchContainerRemoval();

        try {
            if (typeof (this.callback) === "function")
                this.callback(this);
        } catch (e) {
            // errors in callback shouldn't invalidate the viewer
            console.log("error with glviewer callback: " + e);
        }

    };

    /**
    * Return intersection records for objects at the specified normalized viewer position.
    *
    * @param {number} x - Normalized horizontal coordinate: -1 at the left edge, +1 at the right edge.
    * @param {number} y - Normalized vertical coordinate: -1 at the bottom edge, +1 at the top edge.
    * @param {Object[]|AtomSelectionSpec} objects - Objects to test, or an atom selection.
    * @return {Object[]} Intersection records sorted by distance, nearest first.
    */
    public targetedObjects(x: number, y: number, objects) {
        this.syncInteractiveMatrices();
        var mouse = {
            x: x,
            y: y,
            z: -1.0
        };
        if (!Array.isArray(objects)) { //assume selection object
            objects = this.selectedAtoms(objects);
        }
        if (objects.length == 0) return [];
        this.raycaster.setFromCamera(mouse, this.camera);
        return this.raycaster.intersectObjects(this.modelGroup, objects);
    };

    /** Convert model coordinates to page coordinates in pixels.
     * @param {XYZ|XYZ[]} coords - A point or list of points with x, y, and z coordinates.
     * @return {Object|Object[]} A point or list of points with x and y page coordinates, matching the input shape.
     */
    public modelToScreen(coords) {
        this.syncInteractiveMatrices();
        let returnsingle = false;
        if (!Array.isArray(coords)) {
            coords = [coords];
            returnsingle = true;
        }

        let ratioX = this.renderer.getXRatio();
        let ratioY = this.renderer.getYRatio();

        let col = this.col;
        let row = this.row;
        let viewxoff = col * (this.WIDTH / ratioX);
        //row is from bottom 
        let viewyoff = (ratioY - row - 1) * (this.HEIGHT / ratioY);

        let results = [];
        let offset = this.canvasOffset();
        // Local to this call so nested projections keep their own working vector.
        const t = coords.length ? new Vector3() : null;
        coords.forEach(coord => {
            t.set(coord.x || 0, coord.y || 0, coord.z || 0);
            t.applyMatrix4(this.modelGroup.matrixWorld);
            this.projector.projectVector(t, this.camera);
            let screenX = (this.WIDTH / ratioX) * (t.x + 1) / 2.0 + offset.left + viewxoff;
            let screenY = -(this.HEIGHT / ratioY) * (t.y - 1) / 2.0 + offset.top + viewyoff;
            results.push({ x: screenX, y: screenY });
        });
        if (returnsingle) results = results[0];
        return results;
    };

    /**
     * For a given screen (x,y) displacement return model displacement
     * @param {number} x - Horizontal displacement in pixels.
     * @param {number} y - Vertical displacement in pixels.
     * @param {number} [modelz] - Depth at which to compute the offset; defaults to the rotation group depth.
     * @return {Vector3} Model displacement.
    */
    public screenOffsetToModel(x: number, y: number, modelz?) {
        this.syncInteractiveMatrices();
        var dx = x / this.WIDTH;
        var dy = y / this.HEIGHT;
        var zpos = (modelz === undefined ? this.rotationGroup.position.z : modelz);
        var q = this.rotationGroup.quaternion;
        var t = new Vector3(0, 0, zpos);
        this.projector.projectVector(t, this.camera);
        t.x += dx * 2;
        t.y -= dy * 2;
        this.projector.unprojectVector(t, this.camera);
        t.z = 0;
        t.applyQuaternion(q);
        return t;
    };

    /**
     * Distance from screen coordinate to model coordinate assuming screen point
     * is projected to the same depth as model coordinate
     * @param {Object} screen - Point with x and y page coordinates in pixels.
     * @param {XYZ} model - Point in model coordinates.
     * @return {number} Distance in model units.
    */
    public screenToModelDistance(screen: XYZ, model) {
        this.syncInteractiveMatrices();
        let offset = this.canvasOffset();

        //convert model to screen to get screen z
        let mvec = new Vector3(model.x, model.y, model.z);
        mvec.applyMatrix4(this.modelGroup.matrixWorld);
        // Retain the world point as scalars while reusing mvec for unprojection.
        // Keep Vector3's constructor defaults when replacing the former copies.
        const mx = mvec.x || 0, my = mvec.y || 0, mz = mvec.z || 0;
        this.projector.projectVector(mvec, this.camera);

        mvec.set(((screen.x - offset.left) * 2 / this.WIDTH - 1) || 0,
            ((screen.y - offset.top) * 2 / -this.HEIGHT + 1) || 0, mvec.z || 0);
        this.projector.unprojectVector(mvec, this.camera);

        const dx = mvec.x - mx, dy = mvec.y - my, dz = mvec.z - mz;
        return Math.sqrt(dx * dx + dy * dy + dz * dz);
    };

    /**
     * Set a callback to call when the view has potentially changed.
     * Mouse/touch redraws are coalesced to display frames, except for linked viewers;
     * the callback runs after each draw, rather than after every input event.
     * @param {function|null} callback - Receives the array returned by getView(); null clears the callback.
     *
    */
    public setViewChangeCallback(callback) {
        if (typeof (callback) === 'function' || callback == null)
            this.viewChangeCallback = callback;
    };

    /**
     * Set a callback called by render() with the current internal state.
     * @param {function|null} callback - Receives the object returned by getInternalState(); null clears the callback.
     *
    */
    public setStateChangeCallback(callback) {
        if (typeof (callback) === 'function' || callback == null)
            this.stateChangeCallback = callback;
    };

    /**
     * Return the viewer's configuration object, not a copy.
     * Use the corresponding viewer methods to update active rendering settings;
     * changing this object alone does not apply every setting.
     * @return {ViewerSpec}
     */
    public getConfig() {
        return this.config;
    };

    /**
     * Replace the stored configuration object. This does not merge with the
     * previous configuration or reinitialize the viewer. Ambient occlusion and
     * transparency settings are applied immediately when supplied; use dedicated setters for other live
     * changes. Many {@link ViewerSpec} settings are read only during creation.
     * @param {ViewerSpec} c - Replacement configuration.
     */
    public setConfig(c: ViewerSpec) {
        // Validate before changing either transparency setting or the configuration.
        if (c.depthPeelLayers !== undefined) GLViewer.validateDepthPeelLayers(c.depthPeelLayers);
        if (c.transparencyMode !== undefined) this.renderer.setTransparencyMode(c.transparencyMode);
        if (c.depthPeelLayers !== undefined) this.renderer.setDepthPeelLayers(c.depthPeelLayers);
        this.config = c;
        if (c.ambientOcclusion) {
            this.renderer.enableAmbientOcclusion(c.ambientOcclusion);
        }
    };

    /** Subscribe to scene renders without eagerly serializing the scene.
     * Returns an unsubscribe function. Camera-only draws do not notify listeners.
     */
    public subscribeStateChanges(listener: () => void): () => void {
        if (this.destroyed) return () => undefined;
        this.stateChangeListeners.add(listener);
        return () => { this.stateChangeListeners.delete(listener); };
    }

    /**
     * Capture models, labels, shapes, volume grids, surfaces and display settings.
     * The detached result survives JSON serialization; executable callbacks are
     * omitted. Surfaces and isosurfaces carry their current geometry, so restoring
     * them does not recompute meshes or wait for surface workers.
     * With compact:true, model appearance is separated into modelStyles so a
     * classroom style edit need not resend coordinates and trajectory frames.
     */
    public getInternalState(options: { compact?: boolean } = {}) {
        const state: any = { version: 2, models: [], shapes: [], labels: [], surfaces: [] };
        if (options.compact) state.modelStyles = [];
        for (let i = 0; i < this.models.length; i++) {
            const model = this.models[i];
            if (!model) { state.models[i] = null; if (options.compact) state.modelStyles[i] = null; continue; }
            const internal = model.getInternalState();
            if (options.compact) {
                const split = GLViewer.splitModelState(internal);
                state.models[i] = split.model;
                state.modelStyles[i] = split.appearance;
            } else state.models[i] = encodeSceneValue(internal);
        }
        state.shapes = this.shapes.map(shape => shape ? shape.getInternalState() : null);
        state.labels = this.labels.map(label => ({ text: label.text, style: encodeSceneValue(label.stylespec),
            hidden: !label.sprite.visible }));
        state.surfaces = Object.keys(this.surfaces).map(id => {
            const surface = this.surfaces[id];
            return { id: Number(id), style: encodeSceneValue(surface.style), atomsel: encodeSceneValue(surface.atomsel),
                allsel: encodeSceneValue(surface.allsel), focus: encodeSceneValue(surface.focus),
                parts: Array.from(surface, (part: SurfObj) => ({ geometry: snapshotGeometry(part.geo),
                    material: GLViewer.snapshotMaterial(part.mat), doubleSided: part.mat instanceof MeshDoubleLambertMaterial,
                    symmetries: encodeSceneValue(part.symmetries) })) };
        });
        state.view = { backgroundColor: this.bgColor, backgroundAlpha: this.bgAlpha,
            projection: this.camera.ortho ? 'orthographic' : 'perspective', slab: this.getSlab(),
            transparencyMode: this.getTransparencyMode(),
            depthPeelLayers: this.getDepthPeelLayers(),
            fog: this.config.disableFog ? false : { fogStart: this.fogStart, fogEnd: this.fogEnd } };
        return state;
    }

    /** Restore a scene snapshot. partial:true replaces only the supplied sections.
     * Models and materialized geometry are installed synchronously. Omitted
     * sections in a full snapshot are cleared, including old model-only snapshots.
     * Callback source strings are never restored or evaluated.
     */
    public setInternalState(state, options: { partial?: boolean } = {}) {
        const transparencyMode = state.view?.transparencyMode;
        if (transparencyMode !== undefined && !['single', 'weighted', 'hybrid', 'exact'].includes(transparencyMode)) {
            throw new Error('Unknown transparency mode: ' + transparencyMode);
        }
        if (state.view?.depthPeelLayers !== undefined) GLViewer.validateDepthPeelLayers(state.view.depthPeelLayers);
        const has = (section: string) => !options.partial || Object.prototype.hasOwnProperty.call(state, section);
        if (has('models')) {
            this.removeAllModels();
            for (let i = 0; i < (state.models || []).length; i++) {
                if (!state.models[i]) continue;
                const model = this.models[i] = new GLModel(i, undefined, this);
                model.setInternalState(decodeSceneValue(state.models[i]));
            }
        }
        if (state.modelStyles) {
            state.modelStyles.forEach((appearance, index) => {
                if (appearance && this.models[index]) GLViewer.applyModelAppearance(this.models[index], appearance);
            });
        }
        if (has('shapes')) {
            this.removeAllShapes();
            this.shapes = (state.shapes || []).map((record, index) => {
                if (!record) return null;
                const shape = record.kind === 'volume' ? GLVolumetricRender.fromInternalState(record) : GLShape.fromInternalState(record);
                shape.shapePosition = index;
                return shape;
            });
        }
        if (has('labels')) {
            this.removeAllLabels();
            for (const record of state.labels || []) {
                const label = this.addLabel(record.text, decodeSceneValue(record.style));
                if (record.hidden) label.hide();
            }
        }
        if (has('surfaces')) {
            this.removeAllSurfaces();
            for (const record of state.surfaces || []) {
                const parts: SurfObj[] = (record.parts || []).map(part => {
                    const material = part.doubleSided ? new MeshDoubleLambertMaterial() : new MeshLambertMaterial();
                    // Subclass defaults are installed after the base constructor;
                    // apply saved values afterward to retain the active side flag.
                    material.setValues(decodeSceneValue(part.material));
                    return { geo: restoreGeometry(part.geometry), mat: material,
                        done: true, finished: false, symmetries: decodeSceneValue(part.symmetries) || [] };
                });
                const surface = new Surface(parts);
                for (const key of ['style', 'atomsel', 'allsel', 'focus']) surface[key] = decodeSceneValue(record[key]);
                this.surfaces[record.id] = surface;
            }
        }
        if (state.view) {
            const view = state.view;
            this.setBackgroundColor(view.backgroundColor, view.backgroundAlpha);
            if (view.projection) this.setProjection(view.projection);
            if (view.transparencyMode !== undefined || this.getTransparencyMode() !== 'single') {
                this.setTransparencyMode(view.transparencyMode ?? 'single');
            }
            if (view.depthPeelLayers !== undefined || this.getDepthPeelLayers() !== 2) {
                this.setDepthPeelLayers(view.depthPeelLayers ?? 2);
            }
            if (view.slab) this.setSlab(view.slab.near, view.slab.far);
            if (view.fog !== undefined) this.enableFog(view.fog);
        }
        this.render();
        return this;
    }

    private static snapshotMaterial(material: Material): any {
        const result = {};
        for (const key of ['opacity', 'transparent', 'wireframe', 'wireframeLinewidth', 'side', 'vertexColors',
            'depthTest', 'depthWrite', 'linewidth', 'color', 'ambient', 'emissive', 'fog', 'visible', 'shading', 'outline',
            'polygonOffset', 'polygonOffsetFactor', 'polygonOffsetUnits', 'alphaTest']) {
            if (material[key] !== undefined) result[key] = encodeSceneValue(material[key]);
        }
        return result;
    }

    private static readonly appearanceFields = new Set(['style', 'color', 'surfaceColor', 'clickable', 'hoverable', 'hidden', 'contextMenuEnabled']);

    private static splitModelState(internal): { model: any; appearance: any } {
        const strip = atoms => atoms.map(atom => {
            if (!atom) return null;
            const result = {};
            for (const key of Object.keys(atom)) if (!GLViewer.appearanceFields.has(key)) result[key] = atom[key];
            return result;
        });
        const records = [], patterns = [], recordKeys = new Map(), patternKeys = new Map();
        const appearance = atoms => {
            const pattern = atoms.map(atom => {
                const style: any = {};
                for (const key of GLViewer.appearanceFields) if (atom?.[key] !== undefined) style[key] = atom[key];
                if (atom?.style) {
                    style.style = { ...atom.style };
                    for (const representation of Object.keys(style.style)) {
                        const spec = style.style[representation];
                        if (typeof spec?.colorfunc === 'function') {
                            style.style[representation] = { ...spec, color: getColorFromStyle(atom, spec).getHex() };
                            delete style.style[representation].colorfunc;
                        }
                    }
                }
                const encoded = encodeSceneValue(style), key = JSON.stringify(encoded);
                if (!recordKeys.has(key)) { recordKeys.set(key, records.length); records.push(encoded); }
                return recordKeys.get(key);
            });
            const key = JSON.stringify(pattern);
            if (!patternKeys.has(key)) { patternKeys.set(key, patterns.length); patterns.push(pattern); }
            return patternKeys.get(key);
        };
        const frames = Array.isArray(internal.frames) ? internal.frames : [];
        // Stable coordinates for stored trajectories: selecting a frame should
        // send frame/appearance changes, not an identical copy of every frame.
        const atoms = Array.isArray(frames[0]) ? frames[0] : internal.atoms;
        const current = appearance(internal.atoms);
        const frameStyles = frames.map(frame => Array.isArray(frame) ? appearance(frame) : null);
        const model = { ...internal, atoms: strip(atoms),
            frames: frames.map(frame => Array.isArray(frame) ? strip(frame) : frame) };
        delete model.hidden;
        if (internal.modelDatas?.[0]) model.modelData = internal.modelDatas[0];
        return { model: encodeSceneValue(model), appearance: { hidden: !!internal.hidden,
            records, patterns, atoms: current, frames: frameStyles } };
    }

    private static applyModelAppearance(model: GLModel, appearance): void {
        const internal = model.getInternalState();
        const apply = (atoms, patternIndex) => {
            const pattern = appearance.patterns[patternIndex];
            if (!pattern) return;
            atoms.forEach((atom, index) => {
                if (!atom || pattern[index] === undefined) return;
                for (const key of GLViewer.appearanceFields) delete atom[key];
                Object.assign(atom, decodeSceneValue(appearance.records[pattern[index]]));
            });
        };
        (internal.frames || []).forEach((frame, index) => { if (Array.isArray(frame)) apply(frame, appearance.frames[index]); });
        apply(internal.atoms, appearance.atoms);
        model.setInternalState({ ...internal, hidden: appearance.hidden });
    }

    /**
     * Set lower and upper limit stops for zoom.
     *
     * Limits are camera-to-model distances in model units. Omitted arguments
     * retain the current limits; a new viewer has no zoom limits.
     * @param {number} [lower] - Minimum distance (zoom-in limit). Zero disables this limit.
     * @param {number} [upper] - Positive maximum distance (zoom-out limit).
     * @example
      $3Dmol.get("data/set1_122_complex.mol2", function(moldata) {
            var m = viewer.addModel(moldata);
            viewer.setStyle({stick:{colorscheme:"Jmol"}});
            viewer.setZoomLimits(100,200);
            viewer.zoomTo();
            viewer.zoom(10); //will not zoom all the way
            viewer.render();
        });
    */
    public setZoomLimits(lower, upper) {
        if (typeof (lower) !== 'undefined') this.config.lowerZoomLimit = lower;
        if (upper) this.config.upperZoomLimit = upper;
        this.rotationGroup.position.z = this.adjustZoomToLimits(this.rotationGroup.position.z);
        this.show();
    };

    /**
     * Update camera distance, field of view, or projection mode.
     * Omitted fields retain their values. Field of view is in degrees, and z is
     * in model units. Call render() to display the change.
     *
     * @param {Object} parameters - new camera parameters, with possible fields
     *                       being fov for the field of view, z for the
     *                       distance to the origin, and orthographic (boolean)
     *                       for kind of projection (default false).
     * @example
      $3Dmol.get("data/set1_122_complex.mol2", function(data) {
            var m = viewer.addModel(data);
            viewer.setStyle({stick:{}});
            viewer.zoomTo();
            viewer.setCameraParameters({ fov: 10 , z: 300 });
            viewer.render();
        });
    */
    public setCameraParameters(parameters) {
        if (parameters.fov !== undefined) {
            this.fov = parameters.fov;
            this.camera.fov = this.fov;
        }

        if (parameters.z !== undefined) {
            this.CAMERA_Z = parameters.z;
            this.camera.position.z = this.CAMERA_Z;
        }
        if (parameters.orthographic !== undefined) {
            this.camera.ortho = parameters.orthographic;
        }
        this.setSlabAndFog();
    };

    public _handleMouseDown(ev) {
        if (this.destroyed) return;
        ev.preventDefault();
        if (!this.scene)
            return;
        var x = this.getX(ev);
        var y = this.getY(ev);
        if (x === undefined)
            return;
        this.isDragging = true;
        this.touchHold = true;
        this.dragStart = {
            x, y,
            // Legacy custom handlers can supply coordinates without either button field.
            button: ev.which || (ev.button === undefined ? 1 : ev.button + 1),
            touchDistance: ev.targetTouches?.length === 2 ? this.calcTouchDistance(ev) : 0,
            rotation: this.rotationGroup.quaternion.clone(),
            modelPosition: this.modelGroup.position.clone(),
            zoom: this.rotationGroup.position.z,
            slab: { near: this.slabNear, far: this.slabFar }
        };

        let self = this;
        if (ev.targetTouches && ev.targetTouches.length === 1) {
            this.longTouchTimeout = setTimeout(function () {
                if (self.destroyed) return;
                if (self.touchHold == true) {
                    // console.log('Touch hold', x,y);
                    self.glDOM = self.renderer.domElement;
                    const touch = ev.targetTouches[0];
                    const newEvent = new PointerEvent('contextmenu', {
                        ...ev,
                        pageX: touch.pageX, pageY: touch.pageY,
                        screenX: touch.screenX, screenY: touch.screenY,
                        clientX: touch.clientX, clientY: touch.clientY,
                    });
                    self.glDOM.dispatchEvent(newEvent);
                }
                else {
                    // console.log('Touch hold ended earlier');

                }
            }, this.longTouchDuration);
        }

    };

    public _handleMouseUp(ev) {
        if (this.destroyed) return;
        this.flushInteractiveRender();
        if (this.destroyed) return;
        // handle touch
        this.touchHold = false;

        // handle selection
        if (this.isDragging && this.scene) { //saw mousedown, haven't moved
            var x = this.getX(ev);
            var y = this.getY(ev);
            if (this.closeEnoughForClick(ev) && this.isInViewer(x, y)) {
                let mouse = this.mouseXY(x, y);
                this.handleClickSelection(mouse.x, mouse.y, ev);
            }
        }

        this.isDragging = false;
    }

    public _handleMouseScroll(ev) {
        if (this.destroyed) return;
        const binding = this.mouseControls.wheel(ev);
        // An unbound wheel belongs to the surrounding page.
        if (binding.action === 'none') return;
        ev.preventDefault();
        if (!this.scene)
            return;

        var x = this.getX(ev);
        var y = this.getY(ev);
        if (x === undefined)
            return;
        if (!this.control_all && !this.isInViewer(x, y)) {
            return;
        }

        resolveWheelMotion(binding, ev, this.HEIGHT, this.mouseWheelMotion);
        if (this.applyWheelMotion(this.mouseWheelMotion)) this.requestInteractiveRender();
    };

    private applyWheelMotion(motion: WheelMotion): boolean {
        // Copy scratch values before any camera operation can invoke caller code.
        const { action, amount, angle } = motion;
        switch (action) {
            case 'none': return false;
            case 'zoom':
            case 'zoomSlab': {
                const startZoom = this.rotationGroup.position.z;
                const target = startZoom + amount * (this.CAMERA_Z - startZoom) * 0.85;
                this.applyMouseZoom(target, action, startZoom, this.slabNear, this.slabFar);
                break;
            }
            case 'roll':
                this.applyMouseRoll(angle, this.rotationGroup.quaternion);
                break;
            case 'slabNear':
            case 'slabFar':
            case 'slabTranslate':
            case 'slabWidth':
                this.applyMouseClipping(action, amount, this.slabNear, this.slabFar);
                break;
            default: return assertNever(action);
        }
        return true;
    }

    /** Apply zoom limits before deriving any coupled clipping adjustment. */
    private applyMouseZoom(target: number, action: 'zoom' | 'focus' | 'zoomSlab', startZoom: number,
        near: number, far: number): void {
        const zoom = this.adjustZoomToLimits(target);
        this.rotationGroup.position.z = zoom;
        switch (action) {
            case 'zoom': return;
            case 'zoomSlab':
                this.applyMouseClipping('slabTranslate', zoom - startZoom, near, far);
                return;
            case 'focus': {
                const ratio = (this.CAMERA_Z - zoom) / Math.max(1, this.CAMERA_Z - startZoom);
                this.applyMouseClipping('slabWidth', (far - near) * (ratio - 1) / 2, near, far);
                return;
            }
            default: assertNever(action);
        }
    }

    /** Mouse clipping operations use offsets relative to the scene center. */
    private applyMouseClipping(action: MouseClippingAction, delta: number, near: number, far: number): void {
        switch (action) {
            case 'slabNear': this.slabNear = Math.min(near + delta, far - 0.01); return;
            case 'slabFar': this.slabFar = Math.max(far + delta, near + 0.01); return;
            case 'slabTranslate':
                this.slabNear = near + delta;
                this.slabFar = far + delta;
                return;
            case 'slabWidth': {
                const center = (near + far) / 2;
                const half = Math.max(0.005, (far - near) / 2 + delta);
                this.slabNear = center - half;
                this.slabFar = center + half;
                return;
            }
            default: assertNever(action);
        }
    }

    /**
     * Return a PNG data URI of the current canvas, including all panels when
     * using {@link createViewerGrid}. Pending interactive redraws are flushed.
     * Call render() first after changing scene contents, and await asynchronous
     * model or surface loading before capturing its result.
     * @return {string} Base64-encoded PNG data URI.
     */
    public pngURI() {
        const canvas = this.getCanvas();
        // A grid screenshot includes every viewer sharing this canvas.
        const owners = GLViewer.canvasOwners.get(canvas);
        if (owners) {
            for (const viewer of owners.viewers) viewer.flushInteractiveRender();
        } else {
            this.flushInteractiveRender();
        }
        return canvas.toDataURL('image/png');
    };

    /**
     * Capture subsequent viewer redraws as an animated PNG data URI.
     * This method does not start an animation or request redraws; use animate(),
     * spin(), or render() to produce them. It temporarily replaces the view-change
     * callback and restores that callback when capture completes.
     * Resolves to undefined if destroy() occurs before all frames are captured.
     * @param {number} [nframes=1] - Number of subsequent redraws to capture.
     * @return {Promise<string|undefined>} Base64-encoded PNG data URI, or undefined on cancellation.
     */
    public apngURI(nframes: number) {
        if (this.destroyed) return Promise.resolve(undefined);
        let viewer = this;
        const canvas = this.getCanvas();
        nframes = nframes ? nframes : 1;
        return new Promise(function (resolve) {
            const cancel = () => resolve(undefined);
            viewer.captureCancellations.add(cancel);
            let framecnt = 0;
            let oldcb = viewer.viewChangeCallback;
            let bufpromise = [];
            let delays = [];
            let lasttime = Date.now();
            viewer.viewChangeCallback = function () {
                delays.push(Date.now() - lasttime);
                lasttime = Date.now();
                bufpromise.push(new Promise(resolve => {
                    canvas.toBlob(function (blob) {
                        blob.arrayBuffer().then(resolve);
                    }, "image/png");
                }));
                framecnt += 1;
                if (framecnt == nframes) {
                    viewer.captureCancellations.delete(cancel);
                    viewer.viewChangeCallback = oldcb;

                    Promise.all(bufpromise).then((buffers) => {
                        //convert to apng
                        let rgbas = [];
                        //have to convert png to rgba, before creating the apng
                        for (let i = 0; i < buffers.length; i++) {
                            let img = decode(buffers[i]);
                            rgbas.push(toRGBA8(img)[0]);
                        }
                        let width = canvas.width;
                        let height = canvas.height;
                        let apng = encode(rgbas, width, height, 0, delays);
                        let blob = new Blob([apng], { type: 'image/png' });
                        let fr = new FileReader();
                        fr.onload = function (e) {
                            resolve(e.target.result);
                        };
                        fr.readAsDataURL(blob);
                    });
                }
            };
        });

    };


    /**
     * Return underlying canvas element.
     */
    public getCanvas(): HTMLCanvasElement {
        return this.glDOM;
    };

    /**
     * Return the underlying WebGL renderer.
     */
    public getRenderer() {
        return this.renderer;
    };

    /**
     * Set the delay before an atom's hover callback runs.
     * The initial viewer delay is 500 milliseconds unless configured otherwise.
     * @param {number} duration - Hover delay in milliseconds.
     */
    public setHoverDuration(duration?: number) {
        this.hoverDuration = duration;
    };

    private mouseXY(x, y): MouseCoordinates {
        //convert to -1..1 coordinates
        let offset = this.canvasOffset();
        let ratioX = this.renderer.getXRatio();
        let ratioY = this.renderer.getYRatio();

        let col = this.col;
        let row = this.row;
        let viewxoff = col * (this.WIDTH / ratioX);
        //row is from bottom 
        let viewyoff = (ratioY - row - 1) * (this.HEIGHT / ratioY);

        let mouseX = ((x - offset.left - viewxoff) / (this.WIDTH / ratioX)) * 2 - 1;
        let mouseY = -((y - offset.top - viewyoff) / (this.HEIGHT / ratioY)) * 2 + 1;

        return {
            x: mouseX, y: mouseY, canvasLeft: offset.left, canvasTop: offset.top,
            viewportX: viewxoff, viewportY: viewyoff,
            viewportWidth: this.WIDTH / ratioX, viewportHeight: this.HEIGHT / ratioY
        };
    }

    /** Adapt mouse/touch coordinates to the gesture interpreter's units. */
    private getMouseDragMotion(ev, x: number, y: number, mouse: MouseCoordinates, start: MouseDragStart): DragMotion {
        const ratioX = this.renderer.getXRatio();
        const ratioY = this.renderer.getYRatio();
        let dy = (y - start.y) / this.HEIGHT;
        let gesture: 'zoom' | 'translate' | undefined;
        if (start.touchDistance !== 0 && ev.targetTouches?.length === 2) {
            gesture = 'zoom';
            dy = (this.calcTouchDistance(ev) - start.touchDistance) * 2 / (this.WIDTH + this.HEIGHT);
        } else if (ev.targetTouches?.length === 3) {
            gesture = 'translate';
        }
        // Touch gestures retain the legacy bindings independently of the mouse preset.
        const binding = ev.targetTouches
            ? resolveLegacyDragBinding(start.button, ev, gesture)
            : this.mouseControls.drag(start.button, ev);
        const input = this.mouseDragInput;
        input.dx = (x - start.x) / this.WIDTH * ratioX;
        input.dy = dy * ratioY;
        input.pixelDx = ratioX * (x - start.x);
        input.pixelDy = ratioY * (y - start.y);
        input.x = mouse.x;
        input.y = mouse.y;
        // Reuse this event's geometry, including layout changes, without a second rect read.
        // Evaluate directly so cancellation cannot move an edge start across the roll threshold.
        input.startX = (start.x - mouse.canvasLeft - mouse.viewportX) / mouse.viewportWidth * 2 - 1;
        input.startY = -(start.y - mouse.canvasTop - mouse.viewportY) / mouse.viewportHeight * 2 + 1;
        resolveDragMotion(binding, input, this.mouseDragMotion);
        return this.mouseDragMotion;
    }

    private applyDragMotion(motion: DragMotion, start: MouseDragStart): boolean {
        // Projection or rendering hooks can dispatch another input event on this viewer.
        const { action, dx, dy, amount, angle, resetZoomAndRotation } = motion;
        if (resetZoomAndRotation) {
            // Rechoose the dominant zoom/roll axis from the original view on every move.
            this.rotationGroup.quaternion.copy(start.rotation);
            this.rotationGroup.position.z = start.zoom;
        }
        switch (action) {
            case 'none': return false;
            case 'rotate':
                this.applyMouseRotation(dx, dy, start.rotation);
                break;
            case 'roll':
                this.applyMouseRoll(angle, start.rotation);
                break;
            case 'translate': {
                const offset = this.screenOffsetToModel(dx, dy);
                this.modelGroup.position.addVectors(start.modelPosition, offset);
                break;
            }
            case 'translateZ': {
                const scale = Math.max(80, (this.CAMERA_Z - start.zoom) * 0.85);
                const offset = new Vector3(0, 0, amount * scale);
                // Like screenOffsetToModel, applyQuaternion converts screen offsets to model coordinates.
                offset.applyQuaternion(start.rotation);
                this.modelGroup.position.addVectors(start.modelPosition, offset);
                break;
            }
            case 'zoom':
            case 'focus':
            case 'zoomSlab': {
                // Legacy scaling uses current zoom, but displacement is measured from drag start.
                const currentZoom = this.rotationGroup.position.z;
                const scale = Math.max(80, (this.CAMERA_Z - currentZoom) * 0.85);
                this.applyMouseZoom(start.zoom + amount * scale, action, start.zoom, start.slab.near, start.slab.far);
                break;
            }
            case 'slab':
                // Preserve the original two-axis clipping behavior, including plane crossing.
                this.slabNear = start.slab.near + dx * 100;
                this.slabFar = start.slab.far - dy * 100;
                break;
            case 'slabNear':
            case 'slabFar':
            case 'slabTranslate':
            case 'slabWidth':
                this.applyMouseClipping(action, amount, start.slab.near, start.slab.far);
                break;
            default: return assertNever(action);
        }
        return true;
    }

    private applyMouseRotation(dx: number, dy: number, start: Quaternion): void {
        const distance = Math.hypot(dx, dy);
        if (distance === 0) return;
        const scale = Math.sin(distance * Math.PI) / distance;
        this.dq.set(Math.cos(distance * Math.PI), 0, scale * dx, -scale * dy);
        this.rotationGroup.quaternion.set(1, 0, 0, 0).multiply(this.dq).multiply(start);
    }

    private applyMouseRoll(angle: number, start: Quaternion): void {
        this.dq.set(0, 0, Math.sin(angle / 2), Math.cos(angle / 2)).multiply(start);
        this.rotationGroup.quaternion.copy(this.dq);
    }

    public _handleMouseMove(ev) { // touchmove
        if (this.destroyed) return;

        clearTimeout(this.hoverTimeout);
        ev.preventDefault();


        let x = this.getX(ev);
        let y = this.getY(ev);
        if (x === undefined)
            return;

        let mouse = this.mouseXY(x, y);

        let self = this;
        // hover timeout
        if (this.current_hover !== null) {
            this.handleHoverContinue(mouse.x, mouse.y);
            if (this.destroyed) return;
        }

        if (!this.control_all && !this.isInViewer(x, y)) {
            return;
        }

        if (!this.scene)
            return;

        if (this.hoverables.length > 0) {
            this.hoverTimeout = setTimeout(
                function () {
                    if (!self.destroyed) self.handleHoverSelection(mouse.x, mouse.y, ev);
                },
                this.hoverDuration);
        }

        const start = this.dragStart;
        if (!this.isDragging || !start)
            return;

        // Cancel longtouch timer to avoid invoking context menu if dragged away from start
        if (ev.targetTouches && (ev.targetTouches.length > 1 ||
            (ev.targetTouches.length === 1 && !this.closeEnoughForClick(ev)))) {
            clearTimeout(this.longTouchTimeout);
        }

        const motion = this.getMouseDragMotion(ev, x, y, mouse, start);
        if (this.applyDragMotion(motion, start)) this.requestInteractiveRender();
    };

    /** User specified function for handling a context menu event.
     * Handler is passed the selected object, x and y in canvas coordinates,
     * and original event.
     */
    public userContextMenuHandler: Function | null = null;

    public _handleContextMenu(ev) {
        if (this.destroyed) return;
        ev.preventDefault();
        const start = this.dragStart;
        if (start && this.closeEnoughForClick(ev)) {
            var x = start.x;
            var y = start.y;
            var offset = this.canvasOffset();
            let mouse = this.mouseXY(x, y);
            let mouseX = mouse.x;
            let mouseY = mouse.y;

            let intersects = this.targetedObjects(mouseX, mouseY, this.contextMenuEnabledObjects);
            var selected = null;
            if (intersects.length) {
                selected = intersects[0].clickable;
            }

            var offset = this.canvasOffset();
            var x = start.x - offset.left;
            var y = start.y - offset.top;
            if (this.userContextMenuHandler) {
                this.userContextMenuHandler(selected, x, y, intersects, ev);
                // We've processed this as a context menu evt; ignore further mouseup / touchend.
                // This is really for touchend after longtouch, since the mouseup for right-click
                // occurs before the contextmenu event.
                this.isDragging = false;
            }
        }
    };


    /**
     * Change the viewer's container element
     * Moves before automatic removal cleanup runs preserve the viewer. Set autoDestroy
     * to false when retaining a detached viewer for later reuse. A detached new container
     * is allowed and is monitored for removal after its first attachment.
     *
     * @param {Object | string} element
     *            Either HTML element or string identifier. Defaults to the current container.

     */
    public setContainer(element) {
        if (this.destroyed) return this;
        let elem = getElement(element) || this.container;
        const previousContainer = this.container;
        this.initContainer(elem);
        if (elem !== previousContainer) {
            this.divwatcher?.unobserve(previousContainer);
            this.divwatcher?.observe(elem);
            this.intwatcher?.unobserve(previousContainer);
            this.intwatcher?.observe(elem);
            this.watchContainerRemoval();
            this.ui?.updateUI();
        } else {
            this.checkContainerRemoval?.();
        }
        this.flushInteractiveRender();
        return this;
    };

    /**
     * Set the background color (default white)
     *
     * @param {ColorSpec}
     *            hex Hexcode specified background color, or standard color spec
     * @param {number}
     *            a Alpha level (default 1.0)
     *
     * @example
     *
     * viewer.setBackgroundColor("green",0.5);


     *
     */
    public setBackgroundColor(hex: ColorSpec, a: number) {
        if (typeof (a) == "undefined") {
            a = 1.0;
        }
        else if (a < 0 || a > 1.0) {
            a = 1.0;
        }
        var c = CC.color(hex);
        this.scene.fog.color = c;
        this.bgColor = c.getHex();
        this.bgAlpha = a;
        this.renderer.setClearColorHex(c.getHex(), a);
        this.show();

        return this;
    };

    /**
     * Set view projection scheme.  Either orthographic or perspective.
     * Default is perspective.  Orthographic can also be enabled on viewer creation
     * by setting orthographic to true in the config object.
     *
     *
     * @example
     viewer.setViewStyle({style:"outline"});
          $3Dmol.get('data/1fas.pqr', function(data){
              viewer.addModel(data, "pqr");
              $3Dmol.get("data/1fas.cube",function(volumedata){
                  viewer.addSurface($3Dmol.SurfaceType.VDW, {opacity:0.85,voldata: new $3Dmol.VolumeData(volumedata, "cube"), volscheme: new $3Dmol.Gradient.RWB(-10,10)},{});
              });
              viewer.zoomTo();

              viewer.setProjection("orthographic");
              viewer.render(callback);
          });
     *
     */
    public setProjection(proj) {
        this.camera.ortho = (proj === "orthographic");
        this.setSlabAndFog();
    };

    /**
     * Select transparency rendering, then call render() to apply.
     *
     * - `single` (default) uses fast single-layer blending.
     * - `weighted` approximates overlapping layers with weighted blending.
     * - `hybrid` peels the front layers (two by default) and blends the rest
     *   by weight. Adjust the count with setDepthPeelLayers().
     * - `exact` counts visible transparent fragments per pixel and uses the
     *   maximum to peel all distinct surface depths. Dense overlaps can be slow.
     *
     * Multilayer modes require WebGL 2 with floating-point color targets and
     * omit transparent outlines. Volumes render separately. Hybrid and exact
     * fall back to weighted if needed. Weighted falls back to single.
     * Each fallback emits a warning.
     * @param {TransparencyMode} mode Transparency mode.
     * @return {GLViewer} This viewer.
     * @see GLViewer#getEffectiveTransparencyMode
     * @example
     viewer.setTransparencyMode('hybrid');
     viewer.setBackgroundColor('white');
     viewer.addSphere({center: {x: -0.8, y: 0, z: 0.5}, radius: 1.6,
         color: 'royalblue', opacity: 0.45});
     viewer.addSphere({center: {x: 0.8, y: 0, z: -0.5}, radius: 1.6,
         color: 'crimson', opacity: 0.45});
     viewer.zoomTo();
     viewer.render();
     */
    public setTransparencyMode(mode: TransparencyMode): this {
        this.renderer.setTransparencyMode(mode);
        this.config.transparencyMode = mode;
        return this;
    }

    /** Return the requested transparency mode, defaulting to "single", even when a fallback is used. */
    public getTransparencyMode(): TransparencyMode {
        return this.renderer?.getTransparencyMode?.() ?? this.config?.transparencyMode ?? 'single';
    }

    private static validateDepthPeelLayers(layers: number): void {
        if (!Number.isSafeInteger(layers) || layers < 1) throw new Error('Depth peel layers must be a positive safe integer.');
    }

    /**
     * Set the number of exact transparent depth layers in hybrid mode, then call render().
     * Defaults to 2. Any positive safe integer is valid. More layers require more
     * passes without increasing peel-buffer memory. Other modes ignore this setting.
     * @param {number} layers Number of depth layers to peel.
     * @return {GLViewer} This viewer.
     * @example
     viewer.setTransparencyMode('hybrid');
     viewer.setDepthPeelLayers(8);
     viewer.setBackgroundColor('white');
     for (var i = 0; i < 6; i++) {
         viewer.addSphere({center: {x: i * 0.35 - 0.9, y: 0, z: -i * 0.7}, radius: 1.4,
             color: i % 2 ? 'royalblue' : 'orange', opacity: 0.3});
     }
     viewer.zoomTo();
     viewer.render();
     */
    public setDepthPeelLayers(layers: number): this {
        this.renderer.setDepthPeelLayers(layers);
        this.config.depthPeelLayers = layers;
        return this;
    }

    /** Return the configured hybrid depth-peel count, defaulting to 2. */
    public getDepthPeelLayers(): number {
        return this.renderer?.getDepthPeelLayers?.() ?? this.config?.depthPeelLayers ?? 2;
    }

    /**
     * Call after render() to get the mode used, including any fallback.
     * getTransparencyMode() retains the requested mode.
     */
    public getEffectiveTransparencyMode(): TransparencyMode {
        return this.renderer?.getEffectiveTransparencyMode?.() ?? this.getTransparencyMode();
    }

    /**
     * Set global view styles.
     *
     * @example
     *   viewer.setViewStyle({style:"outline"});
          $3Dmol.get('data/1fas.pqr', function(data){
              viewer.addModel(data, "pqr");
              $3Dmol.get("data/1fas.cube",function(volumedata){
                  viewer.addSurface($3Dmol.SurfaceType.VDW, {opacity:0.85,voldata: new $3Dmol.VolumeData(volumedata, "cube"), volscheme: new $3Dmol.Gradient.RWB(-10,10)},{});
              });
              viewer.zoomTo();
              viewer.render(callback);
          });
     *
     */
    public setViewStyle(parameters: ViewStyle) {
        parameters = parameters || {};
        parameters.style = parameters.style || "";

        if (parameters.style.includes("outline")) {
            this.renderer.enableOutline(parameters);
        } else {
            this.renderer.disableOutline();
        }
        if (parameters.style.includes("ambientOcclusion")) {
            var params: any = {};
            if (parameters.strength !== undefined) params.strength = parameters.strength;
            if (parameters.radius !== undefined) params.radius = parameters.radius;
            this.renderer.enableAmbientOcclusion(params);
        } else {
            this.renderer.disableAmbientOcclusion();
        }
        return this;
    };


    private updateSize() {
        this.renderer.setSize(this.WIDTH, this.HEIGHT);
        this.ASPECT = this.renderer.getAspect(this.WIDTH, this.HEIGHT);
        this.renderer.setSize(this.WIDTH, this.HEIGHT);
        this.camera.aspect = this.ASPECT;
        this.camera.updateProjectionMatrix();
    }
    /**
     * Set the canvas width independently of the HTML container. This is probably not what you want.
     * For responsive layouts, size the container with CSS and use {@link GLViewer#resize}.
     *
     * @param {number} w Width in pixels
     */
    public setWidth(w: number) {
        this.WIDTH = w || this.WIDTH;
        this.updateSize();
        return this;
    };

    /**
     * Set the canvas height independently of the HTML container. This is probably not what you want.
     * For responsive layouts, size the container with CSS and use {@link GLViewer#resize}.
     *
     * @param {number} h Height in pixels
     */
    public setHeight(h: number) {
        this.HEIGHT = h || this.HEIGHT;
        this.updateSize();
        return this;
    };

    /**
     * Resize viewer according to containing HTML element's dimensions
     *
     */
    public resize() {
        if (this.destroyed) return this;
        this.checkContainerRemoval?.();
        this.WIDTH = this.getWidth();
        this.HEIGHT = this.getHeight();
        let regen = false;
        if (this.renderer.isLost() && this.WIDTH > 0 && this.HEIGHT > 0) {
            //create new context
            let resetcanvas = false;
            let currentcanvas = this.container.querySelector('canvas');
            if (currentcanvas && currentcanvas != this.renderer.getCanvas()) {
                //canvas has been replaced, use new one
                this.config.canvas = currentcanvas;
            } else {
                currentcanvas.remove(); //remove existing
                if (this.config && this.config.canvas != undefined) {
                    delete this.config.canvas;
                    resetcanvas = true;
                }
            }
            this.setupRenderer();
            this.initContainer(this.container);
            this.renderer.setClearColorHex(this.bgColor, this.config.backgroundAlpha);

            regen = true;
            if (resetcanvas) {
                this.config.canvas = this.renderer.getCanvas();
            }
        }
        if (this.WIDTH == 0 || this.HEIGHT == 0) {
            if (this.animated) this._viewer.pauseAnimate();
        } else if (this.animated) {
            this._viewer.resumeAnimate();
        }
        this.updateSize();

        if (regen) { //restored rendere, need to regenerate scene
            let options = this.renderer.supportedExtensions();
            options.regen = true;
            if (this.viewers) {
                for (let i = 0, n = this.viewers.length; i < n; i++) {
                    for (let j = 0, m = this.viewers[i].length; j < m; j++) {
                        this.viewers[i][j]?.render(null, options);
                    }
                }
            }
            this._viewer.render(null, options);
        } else if (this.WIDTH > 0 && this.HEIGHT > 0) {
            this.show();
        }

        return this;
    };


    /**
     * Return specified model
     *
     * @param {number|GLModel} [id] - Model or model ID. Missing or unknown IDs use the last model.
     * @return {GLModel|null} The requested model, or null if there are no models.
     *
     * @example // Retrieve reference to first GLModel added var m =
     *    $3Dmol.download("pdb:1UBQ",viewer,{},function(m1){
              $3Dmol.download("pdb:1UBI", viewer,{}, function(m2) {
                viewer.zoomTo();
                m1.setStyle({cartoon: {color:'green'}});
                //could use m2 here as well
                viewer.getModel().setStyle({cartoon: {color:'blue'}});
                viewer.render();
            })
          });
     */
    public getModel(id?: number | GLModel) {
        if (id === undefined) {
            return this.models.length == 0 ? null : this.models[this.models.length - 1];
        }
        if (id instanceof GLModel) {
            return id;
        }
        if (!(id in this.models)) {
            if (this.models.length == 0)
                return null;
            else
                return this.models[this.models.length - 1]; //get last model if no (or invalid) id specified
        }
        return this.models[id];
    };

    /** Return a new array of the viewer's live models in creation order.
     * Removed model slots are omitted; each model retains its original getID().
     */
    public getModels(): GLModel[] {
        return this.models.filter(model => !!model);
    }


    /**
     * Continuously rotate a scene around the specified axis.
     *
     * Call `spin(false)` to stop spinning.
     *
     * @param  {string|boolean|Array} axis
     *            [axis] - Axis ("x", "y", "z", "vx", "vy", or "vz") to rotate around.
     *            Default "y".  View relative (rather than model relative) axes are prefixed with v.
     * @param  {number} speed
     *            [speed] - Speed multiplier for spinning the viewer. 1 is default and a negative
     *             value reverses the direction of the spin.
     * @param {boolean} only_when_visable
     *            [only_when_visable] - if true, will only update spin when canvas is visible
     *
     */
    public spin(axis, speed: number = 1, only_when_visable: boolean = false) {
        if (this.destroyed) return;
        clearInterval(this.spinInterval);
        if (typeof axis == 'undefined')
            axis = 'y';
        if (typeof axis == "boolean") {
            if (!axis)
                return;
            else
                axis = 'y';
        }

        if (Array.isArray(axis)) {
            axis = { x: axis[0], y: axis[1], z: axis[2] };
        }
        //out of bounds check

        var viewer = this;

        this.spinInterval = setInterval(
            function () {
                if (viewer.destroyed) return;
                if (!viewer.getCanvas().isConnected && viewer.renderer.isLost()) {
                    clearInterval(viewer.spinInterval);
                }
                if (!only_when_visable || (viewer.container.checkVisibility && viewer.container.checkVisibility())) {
                    viewer.rotate(1 * speed, axis);
                }
            }, 25);

    };

    private scheduleMotion(callback: () => void, delay: number) {
        const timer = setTimeout(() => {
            this.motionTimers.delete(timer);
            if (!this.destroyed) callback();
        }, delay);
        this.motionTimers.add(timer);
    }

    //animate motion between current position and passed position
    // can set some parameters to null
    //if fixed is true will enforce the request animation, otherwise
    //does relative updates
    //positions objects have modelggroup position, rotation group position.z,
    //and rotationgroup quaternion
    //return array includes final position, but not current
    //the returned array includes an animate method
    private animateMotion(duration: number, fixed: boolean, mpos: Vector3, rz: number, rot: Quaternion, cam: Vector3) {
        if (this.destroyed) return;
        var interval = 20;
        var nsteps: number = Math.ceil(duration / interval);
        if (nsteps < 1) nsteps = 1;
        this.incAnim();

        var curr = {
            mpos: this.modelGroup.position.clone(),
            rz: this.rotationGroup.position.z,
            rot: this.rotationGroup.quaternion.clone(),
            cam: this.lookingAt.clone()
        };

        if (fixed) { //precompute path and stick to it
            let steps = new Array(nsteps);
            for (let i = 0; i < nsteps; i++) {
                let frac = (i + 1) / nsteps;
                let next: any = { mpos: curr.mpos, rz: curr.rz, rot: curr.rot };
                next.mpos = mpos.clone().sub(curr.mpos).multiplyScalar(frac).add(curr.mpos);
                next.rz = curr.rz + frac * (rz - curr.rz);
                next.rot = GLViewer.slerp(curr.rot, rot, frac);
                next.cam = cam.clone().sub(curr.cam).multiplyScalar(frac).add(curr.cam);
                steps[i] = next;
            }

            let step = 0;
            let self = this;
            let callback = function () {
                var p = steps[step];
                step += 1;
                self.modelGroup.position = p.mpos;
                self.rotationGroup.position.z = p.rz;
                self.rotationGroup.quaternion = p.rot;
                self.camera.lookAt(p.cam);

                if (step < steps.length) {
                    self.scheduleMotion(callback, interval);
                } else {
                    self.decAnim();
                }
                self.show();
            };
            this.scheduleMotion(callback, interval);

        } else { //relative update
            var delta: any = {};
            let frac = 1.0 / nsteps;
            if (mpos) {
                delta.mpos = mpos.clone().sub(curr.mpos).multiplyScalar(frac);
            }
            if (typeof (rz) != 'undefined' && rz != null) {
                delta.rz = frac * (rz - curr.rz);
            }
            if (rot) {
                var next = GLViewer.slerp(curr.rot, rot, frac);
                //comptute step delta rotation
                delta.rot = curr.rot.clone().inverse().multiply(next);
            }
            if (cam) {
                delta.cam = cam.clone().sub(curr.cam).multiplyScalar(frac);
            }
            let step = 0.0;
            let self = this;
            let callback = function () {
                step += 1;
                if (delta.mpos) {
                    self.modelGroup.position.add(delta.mpos);
                }
                if (delta.rz) {
                    self.rotationGroup.position.z += delta.rz;
                }
                if (delta.rot) {
                    self.rotationGroup.quaternion.multiply(delta.rot);
                }
                if (delta.cam) {
                    self.lookingAt.add(delta.cam);
                    self.camera.lookAt(self.lookingAt);
                }

                if (step < nsteps) {
                    self.scheduleMotion(callback, interval);
                } else {
                    self.decAnim();
                }
                self.show();
            };
            this.scheduleMotion(callback, interval);
        }
    };

    /**
     * Rotate scene by angle degrees around axis
     *
     * @param {number}
     *            [angle] - Angle, in degrees, to rotate by.
     * @param {string}
     *            [axis] - Axis ("x", "y", "z", "vx", "vy", or "vz") to rotate around.
     *            Default "y".  View relative (rather than model relative) axes are prefixed with v.
     *            Axis can also be specified as a vector.
     * @param {number}
     *            [animationDuration] - an optional parameter that denotes
     *            the duration of the rotation animation in milliseconds. Default 0 (no animation)
     * @param {boolean} [fixedPath] - if true animation is constrained to
     *      requested motion, overriding updates that happen during the animation         *
     * @example     $3Dmol.download('cid:4000', viewer, {}, function() {
    viewer.setStyle({stick:{}});
    viewer.zoomTo();
    viewer.rotate(90,'y',1);
    viewer.render(callback);
    });

     *
     */
    public rotate(angle: number, axis: any = "y", animationDuration: number = 0, fixedPath: boolean = false) {

        if (axis == "x") {
            axis = { x: 1, y: 0, z: 0 };
        } else if (axis == "y") {
            axis = { x: 0, y: 1, z: 0 };
        } else if (axis == "z") {
            axis = { x: 0, y: 0, z: 1 };
        }

        //support rotating with respect to view axis, not model
        if (axis == "vx") {
            axis = { vx: 1, vy: 0, vz: 0 };
        } else if (axis == "vy") {
            axis = { vx: 0, vy: 1, vz: 0 };
        } else if (axis == "vz") {
            axis = { vx: 0, vy: 0, vz: 1 };
        }

        if (typeof (axis.vx) !== 'undefined') {
            var vaxis = new Vector3(axis.vx, axis.vy, axis.vz);
            vaxis.applyQuaternion(this.rotationGroup.quaternion);
            axis = { x: vaxis.x, y: vaxis.y, z: vaxis.z };
        }

        var rangle = Math.PI * angle / 180.0;
        var s = Math.sin(rangle / 2.0), c = Math.cos(rangle / 2.0);
        // Consumed before show() or animation callbacks; mouse rotation also resets dq.
        var q = this.dq.set((axis.x * s) || 0, (axis.y * s) || 0, (axis.z * s) || 0, c).normalize();

        if (animationDuration) {
            var final = new Quaternion().copy(this.rotationGroup.quaternion).multiply(q);//final
            this.animateMotion(animationDuration, fixedPath,
                this.modelGroup.position,
                this.rotationGroup.position.z,
                final,
                this.lookingAt);
        } else { //not animated
            this.rotationGroup.quaternion.multiply(q);
            this.show();
        }
        return this;

    };

    public surfacesFinished() {
        for (var key in this.surfaces) {
            if (!this.surfaces[key][0].done) {
                return false;
            }
        }
        return true;
    };

    /** Returns an array representing the current viewpoint.
     * Translation, zoom, and rotation quaternion.
     * @returns {Array.<number>} [ pos.x, pos.y, pos.z, rotationGroup.position.z, q.x, q.y, q.z, q.w ]
     *  */
    public getView() {
        if (!this.modelGroup)
            return [0, 0, 0, 0, 0, 0, 0, 1];
        var pos = this.modelGroup.position;
        var q = this.rotationGroup.quaternion;
        return [pos.x, pos.y, pos.z, this.rotationGroup.position.z, q.x, q.y,
        q.z, q.w];
    };

    /** Restore translation, zoom, and rotation from {@link GLViewer#getView}.
     * Invalid arrays are ignored. This restores the viewpoint only, not models,
     * styles, projection settings, or clipping planes.
     * @param {Array.<number>} arg - Eight finite numbers in getView() order. A legacy
     * ten-number array may append the rotation group's x and y translation.
     * @param {boolean} [nolink=false] - Suppress updates to linked viewers.
     * @return {GLViewer} This viewer.
     */
    public setView(arg, nolink?) {

        if (!Array.isArray(arg) || (arg.length !== 8 && arg.length !== 10))
            return this;
        for (let i = 0; i < arg.length; i++) {
            if (!Number.isFinite(arg[i])) return this;
        }

        if (!this.modelGroup || !this.rotationGroup)
            return this;
        this.modelGroup.position.x = arg[0];
        this.modelGroup.position.y = arg[1];
        this.modelGroup.position.z = arg[2];
        this.rotationGroup.position.z = arg[3];
        this.rotationGroup.quaternion.x = arg[4];
        this.rotationGroup.quaternion.y = arg[5];
        this.rotationGroup.quaternion.z = arg[6];
        this.rotationGroup.quaternion.w = arg[7];
        if (typeof (arg[8]) != "undefined") {
            this.rotationGroup.position.x = arg[8];
            this.rotationGroup.position.y = arg[9];
        }

        this.show(nolink);
        return this;

    };

    /**
     * Add a drawing pass of your own, for shapes computed in a shader instead of built from triangles (see addCustom for those). None by
     * default. It is called once a frame, after the opaque objects and before see-through ones and labels, with the frame's framebuffer and
     * viewport bound: what it draws meets the scene's depth, and see-through objects in front of it cover it. Takes effect at the next render.
     *
     * The pass may change GL bindings and rendering state; 3Dmol restores what it relies on. Colour is premultiplied by alpha. 3Dmol applies
     * no fog, outline or ambient occlusion to what a pass draws, and picking does not see it. Make GL objects for the context given: after a lost context the
     * next call receives a new one. Without WebGL 2 the pass receives the WebGL 1 context. An error thrown by a pass is logged and the frame
     * goes on. tests/auto/tests/testownpass.js is a complete pass.
     *
     * Passes must not add or remove passes while a pass is running, including removing themselves. Register and remove passes between
     * frames instead. The caller owns and must release any GL resources it creates; removing a pass only unregisters its callback. Finish
     * any queries or transform feedback before returning. Do not modify or delete 3Dmol's framebuffer attachments, textures, programs or
     * buffers. Registrations survive context replacement and are removed when the viewer is destroyed.
     *
     * @param {function} fn - receives an object with gl, framebuffer, viewport, view and projection: the context, the frame's framebuffer (null for the canvas) and
     *   viewport, and the matrices from model coordinates (as atoms have them) to the camera and from the camera to clip space (column-major,
     *   16 numbers)
     * @return {function} a function that removes the pass; repeated calls and calls after viewer destruction are harmless
     */
    public addOwnPass(fn: (info: { gl: WebGLRenderingContext | WebGL2RenderingContext, framebuffer: WebGLFramebuffer | null, viewport: Int32Array, view: Float32Array, projection: Float32Array }) => void) {
        const pass = (info) => {
            const view = new Matrix4().multiplyMatrices(this.camera.matrixWorldInverse, this.modelGroup.matrixWorld);
            fn({ gl: info.gl, framebuffer: info.framebuffer, viewport: info.viewport, view: view.elements, projection: this.camera.projectionMatrix.elements });
        };
        const passes = this.renderer.ownPasses;
        passes.push(pass);
        return () => {
            const k = passes.indexOf(pass);
            if (k >= 0) passes.splice(k, 1);
        };
    }

    // apply styles, models, etc in viewer
    /**
     * Rebuild and draw the current scene after adding or removing models,
     * changing styles, or updating interaction settings. This is synchronous;
     * it does not wait for downloads, frame loading, or surface computation.
     * Await those operations separately before rendering their completed result.
     * @param {function} [callback] - Called with this viewer after the draw.
     * @param {Object} [exts] - Internal renderer extension options; normally omitted.
     * @return {GLViewer} This viewer, for chaining.
     */
    public render(callback?, exts?) {
        if (this.destroyed) return this;
        this.renderer.setViewport();
        this.updateClickables(); //must render for clickable styles to take effect
        var view = this.getView();

        for (const listener of this.stateChangeListeners || []) listener();
        if (this.destroyed) return this;
        if (this.stateChangeCallback) {
            // Legacy callbacks receive a snapshot; subscriptions can defer capture.
            this.stateChangeCallback(this.getInternalState());
            if (this.destroyed) return this;
        }

        var i, n;
        if (!exts) exts = this.renderer.supportedExtensions();
        for (i = 0; i < this.models.length; i++) {
            if (this.models[i]) {
                this.models[i].globj(this.modelGroup, exts);
            }
        }

        for (i = 0; i < this.shapes.length; i++) {
            if (this.shapes[i]) { //exists
                if ((typeof (this.shapes[i].frame) === 'undefined' || this.viewer_frame < 0 ||
                    this.shapes[i].frame < 0 || this.shapes[i].frame == this.viewer_frame)) {
                    this.shapes[i].globj(this.modelGroup, exts);
                } else { //should not be displayed in current frame
                    this.shapes[i].removegl(this.modelGroup);
                }
            }
        }

        for (i = 0; i < this.labels.length; i++) {
            if (exts.regen) {
                this.labels[i].dispose();
                this.modelGroup.remove(this.labels[i].sprite);
                this.labels[i].setContext();
                this.modelGroup.add(this.labels[i].sprite);
            }
            if (this.labels[i] && typeof (this.labels[i].frame) != 'undefined' && this.labels[i].frame >= 0) { //exists and has frame specifier
                this.modelGroup.remove(this.labels[i].sprite);
                if (this.viewer_frame < 0 || this.labels[i].frame == this.viewer_frame) {
                    this.modelGroup.add(this.labels[i].sprite);
                }
            }
        }

        let retiredSurfaceMaterials: Set<Material> | undefined;
        for (i in this.surfaces) { // this is an object with possible holes
            if (!this.surfaces.hasOwnProperty(i)) continue;
            var surfArr = this.surfaces[i];
            for (n = 0; n < surfArr.length; n++) {
                if (surfArr.hasOwnProperty(n)) {
                    var geo = surfArr[n].geo;
                    // async surface generation can cause
                    // the geometry to be webgl initialized before it is fully
                    // formed; force various recalculations until full surface
                    // is available
                    if (!surfArr[n].finished || exts.regen) {
                        geo.verticesNeedUpdate = true;
                        geo.elementsNeedUpdate = true;
                        geo.normalsNeedUpdate = true;
                        geo.colorsNeedUpdate = true;
                        geo.buffersNeedUpdate = true;
                        surfArr[n].mat.needsUpdate = true;

                        if (surfArr[n].done) {
                            surfArr[n].finished = true;
                        }

                        // remove partially rendered surface
                        if (surfArr[n].lastGL) {
                            this.modelGroup.remove(surfArr[n].lastGL);
                            if (surfArr[n].lastGLMaterial && surfArr[n].lastGLMaterial !== surfArr[n].mat) {
                                if (!retiredSurfaceMaterials) retiredSurfaceMaterials = new Set<Material>();
                                retiredSurfaceMaterials.add(surfArr[n].lastGLMaterial);
                            }
                        }
                        surfArr[n].lastGLMaterial = surfArr[n].mat;

                        // create new surface
                        var smesh = null;

                        if (surfArr[n].mat instanceof LineBasicMaterial) {
                            //special case line meshes
                            smesh = new Line(geo, surfArr[n].mat);
                        }
                        else {
                            if (surfArr[n].mat.wireframe) {
                                geo.setUpWireframe();
                            }
                            smesh = new Mesh(geo, surfArr[n].mat);
                        }
                        if (surfArr[n].mat.transparent && surfArr[n].mat.opacity == 0) {
                            //don't bother with hidden surfaces
                            smesh.visible = false;
                        } else {
                            smesh.visible = true;
                        }
                        if (surfArr[n].symmetries.length > 1 ||
                            (surfArr[n].symmetries.length == 1 &&
                                !(surfArr[n].symmetries[0].isIdentity()))) {
                            var j;
                            var tmeshes = new Object3D(); //transformed meshes
                            for (j = 0; j < surfArr[n].symmetries.length; j++) {
                                var tmesh = smesh.clone();
                                tmesh.matrix = surfArr[n].symmetries[j];
                                tmesh.matrixAutoUpdate = false;
                                tmeshes.add(tmesh);
                            }
                            surfArr[n].lastGL = tmeshes;
                            this.modelGroup.add(tmeshes);
                        }
                        else {
                            surfArr[n].lastGL = smesh;
                            this.modelGroup.add(smesh);
                        }
                    } // else final surface already there
                }
            }
        }

        if (retiredSurfaceMaterials) this.disposeUnusedSurfaceMaterials(retiredSurfaceMaterials);
        this.setView(view); // Calls show() => renderer render
        if (this.destroyed) return this;
        if (typeof callback === 'function') {
            callback(this);
        }
        return this;
    };

    /* @param {AtomSelectionSpec|any} sel
     * @return list of models specified by sel
     */
    private getModelList(sel: any): GLModel[] {
        let ms: GLModel[] = [];
        if (typeof sel === 'undefined' || typeof sel.model === "undefined") {
            for (let i = 0; i < this.models.length; i++) {
                if (this.models[i])
                    ms.push(this.models[i]);
            }
        } else { // specific to some models
            let selm: any = sel.model;
            if (!Array.isArray(selm))
                selm = [selm];

            for (let i = 0; i < selm.length; i++) {
                //allow referencing models by order of creation
                if (typeof selm[i] === 'number') {
                    var index = selm[i];
                    //support python backward indexing
                    if (index < 0) index += this.models.length;
                    if (this.models[index]) ms.push(this.models[index]);
                } else {
                    ms.push(selm[i]);
                }
            }
        }

        return ms;
    }
    /**
     *
     * @param {AtomSelectionSpec}
     *            sel
     * @return {AtomSpec[]}
     */
    private getAtomsFromSel(sel: AtomSelectionSpec): AtomSpec[] {
        var atoms = [];
        if (typeof (sel) === "undefined")
            sel = {};

        var ms = this.getModelList(sel);

        for (let i = 0; i < ms.length; i++) {
            atoms = atoms.concat(ms[i].selectedAtoms(sel));
        }

        return atoms;
    }

    /**
     *
     * @param {AtomSpec}
     *            atom
     * @param {AtomSelectionSpec}
     *            sel
     * @return {boolean}
     */
    private atomIsSelected(atom: AtomSpec, sel: AtomSelectionSpec) {
        if (typeof (sel) === "undefined")
            sel = {};

        var ms = this.getModelList(sel);

        for (var i = 0; i < ms.length; i++) {
            if (ms[i].atomIsSelected(atom, sel))
                return true;
        }

        return false;
    }


    /** Return atoms matching a selection across the selected models.
     * Selection is evaluated separately in each model; distance-based selectors
     * such as within do not search other models. Returned atoms are live model
     * objects, not copies.
     * @param {AtomSelectionSpec} [sel={}] - Selection; omitted selects all atoms.
     * @return {AtomSpec[]} Matching atoms from the models' current frames.
     */
    public selectedAtoms(sel: AtomSelectionSpec): AtomSpec[] {
        return this.getAtomsFromSel(sel);
    };

    /**
    * Returns valid values for the specified attribute in the given selection
    * @param {string} attribute
    * @param {AtomSelectionSpec} sel
    * @return {string[]}
    *
    */
    public getUniqueValues(attribute: string, sel?: AtomSelectionSpec) {
        if (typeof (sel) === "undefined")
            sel = {};
        var atoms = this.getAtomsFromSel(sel);
        var values = {};

        for (var atom in atoms) {
            if (atoms[atom].hasOwnProperty(attribute)) {
                var value = atoms[atom][attribute];
                values[value] = true;
            }
        }

        return Object.keys(values);
    };

    /**
     * Return the original PDB atom records saved during parsing.
     * Use only with atoms that have a pdbline field. The output retains original
     * coordinates and does not serialize later coordinate edits, bonds, or headers.
     * @param {AtomSelectionSpec} [sel={}] - Atoms whose original records are included.
     * @return {string} Original records separated by newlines.
     */
    public pdbData(sel: AtomSelectionSpec) {
        var atoms = this.getAtomsFromSel(sel);
        var ret = "";
        for (var i = 0, n = atoms.length; i < n; ++i) {
            ret += atoms[i].pdbline + "\n";
        }
        return ret;
    };


    /**
     * Zoom current view by a constant factor
     *
     * @param {number}
     *            [factor] - Magnification factor. Values greater than 1
     *            will zoom in, less than one will zoom out. Default 2.
     * @param {number}
     *            [animationDuration] - an optional parameter that denotes
     *            the duration of a zoom animation
     * @param {Boolean} [fixedPath] - if true animation is constrained to
     *      requested motion, overriding updates that happen during the animation
     * @example
    $3Dmol.get('data/4csv.pdb', function(data) {
    viewer.addModel(data,'pdb');
    viewer.setStyle({cartoon:{},stick:{}});
    viewer.zoomTo()
    viewer.zoom(2,1000);
    viewer.render();
    });

         */
    public zoom(factor: number = 2, animationDuration: number = 0, fixedPath: boolean = false) {
        var scale = (this.CAMERA_Z - this.rotationGroup.position.z) / factor;
        var final_z = this.CAMERA_Z - scale;

        if (animationDuration > 0) {
            this.animateMotion(animationDuration, fixedPath,
                this.modelGroup.position,
                this.adjustZoomToLimits(final_z),
                this.rotationGroup.quaternion,
                this.lookingAt);
        } else { //no animation
            this.rotationGroup.position.z = this.adjustZoomToLimits(final_z);
            this.show();
        }
        return this;
    };

    /**
     * Translate current view by x,y screen coordinates
     * This pans the camera rather than translating the model.
     *
     * @param {number} x Relative change in view coordinates of camera
     * @param {number} y Relative change in view coordinates of camera
     * @param {number}
     *            [animationDuration] - an optional parameter that denotes
     *            the duration of the translation animation in milliseconds
     * @param {Boolean} [fixedPath] - if true animation is constrained to
     *      requested motion, overriding updates that happen during the animation         *
     * @example     $3Dmol.get('data/4csv.pdb', function(data) {
    viewer.addModel(data,'pdb');
    viewer.setStyle({cartoon:{},stick:{}});
    viewer.zoomTo();
    viewer.translate(200,50);
    viewer.rotate(90,'z');
    viewer.render(callback);
    });
     */
    public translate(x: number, y: number, animationDuration: number = 0, fixedPath: boolean = false) {
        this.syncInteractiveMatrices();
        var dx = x / this.WIDTH;
        var dy = y / this.HEIGHT;
        var v = new Vector3(0, 0, -this.CAMERA_Z);

        this.projector.projectVector(v, this.camera);
        v.x -= dx;
        v.y -= dy;
        this.projector.unprojectVector(v, this.camera);
        v.z = 0;

        var final_position = this.lookingAt.clone().add(v);
        if (animationDuration > 0) {
            this.animateMotion(animationDuration, fixedPath,
                this.modelGroup.position,
                this.rotationGroup.position.z,
                this.rotationGroup.quaternion,
                final_position);
        } else { //no animation
            this.lookingAt = final_position;
            this.camera.lookAt(this.lookingAt);
            this.show();
        }
        return this;
    };

    /**
     * Translate current models by x,y screen coordinates
     * This translates the models relative to the current view. It does
     * not change the center of rotation.
     *
     * @param {number} x Relative change in x screen coordinate
     * @param {number} y Relative change in y screen coordinate
     * @param {number}
     *            [animationDuration] - an optional parameter that denotes
     *            the duration of the translation animation in milliseconds
     * @param {Boolean} [fixedPath] - if true animation is constrained to
     *      requested motion, overriding updates that happen during the animation         *
     * @example     $3Dmol.get('data/4csv.pdb', function(data) {
    viewer.addModel(data,'pdb');
    viewer.setStyle({cartoon:{},stick:{}});
    viewer.zoomTo();
    viewer.translateScene(200,50);
    viewer.rotate(90,'z'); // will no longer be around model center
    viewer.render(callback);
    });
     */
    public translateScene(x: number, y: number, animationDuration: number = 0, fixedPath = false) {

        var t = this.screenOffsetToModel(x, y);
        var final_position = this.modelGroup.position.clone().add(t);

        if (animationDuration > 0) {
            this.animateMotion(animationDuration, fixedPath,
                final_position,
                this.rotationGroup.position.z,
                this.rotationGroup.quaternion,
                this.lookingAt);
        } else { //no animation
            this.modelGroup.position = final_position;
            this.show();
        }
        return this;
    };

    /**
     * Adjust slab to fully enclose selection (default everything).
     *
     * @param {AtomSelectionSpec} sel
     *            Selection specification specifying model and atom
     *            properties to select. Default: all atoms in viewer
     * @example
            $3Dmol.get('data/1jpy.cif', function(data) {
              let m = viewer.addModel(data);
              viewer.setStyle('stick');
              viewer.zoomTo({resn:'NAG',chain:'B'});
              viewer.fitSlab({resn:'NAG',chain:'B'});
              viewer.render();
    });
     */
    public fitSlab(sel: AtomSelectionSpec) {
        sel = sel || {};
        var atoms = this.getAtomsFromSel(sel);
        var tmp = getExtent(atoms);

        // fit to bounding box
        var x = tmp[1][0] - tmp[0][0],
            y = tmp[1][1] - tmp[0][1],
            z = tmp[1][2] - tmp[0][2];

        var maxD = Math.hypot(x, y, z);
        if (maxD < 5)
            maxD = 5;

        // use full bounding box for slab/fog
        this.slabNear = -maxD / 1.9;
        this.slabFar = maxD / 2;

        return this;
    };

    /**
     * Re-center the viewer around the provided selection (unlike zoomTo, does not zoom).
     *
     * @param {AtomSelectionSpec}
     *            [sel] - Selection specification specifying model and atom
     *            properties to select. Default: all atoms in viewer
     * @param {number}
     *            [animationDuration] - an optional parameter that denotes
     *            the duration of the centering animation in milliseconds
     * @param {Boolean} [fixedPath] - if true animation is constrained to
     *      requested motion, overriding updates that happen during the animation         *
     * @example // if the user were to pass the animationDuration value to
     *           // the function like so viewer.zoomTo({resn:'STI'},1000);
     *         //   the program would center on resn 'STI' over the course
     *         //   of 1 second(1000 milleseconds).
     *  // Reposition to centroid of all atoms of all models in this
     * //viewer glviewer.center();
    $3Dmol.get('data/4csv.pdb', function(data) {
    viewer.addModel(data,'pdb');
    viewer.setStyle({cartoon:{},stick:{}});
    viewer.center();
    viewer.render(callback);
    });
     */
    public center(sel: AtomSelectionSpec = {}, animationDuration: number = 0, fixedPath: boolean = false) {
        var allatoms, alltmp;
        var atoms = this.getAtomsFromSel(sel);
        var tmp = getExtent(atoms);

        if (isEmptyObject(sel)) {
            //include shapes when zooming to full scene
            //TODO: figure out a good way to specify shapes as part of a selection
            this.shapes.forEach((shape) => {
                if (shape && shape.boundingSphere && shape.boundingSphere.center) {
                    var c = shape.boundingSphere.center;
                    var r = shape.boundingSphere.radius;
                    if (r > 0) {
                        //make sure full shape is visible
                        atoms.push(new Vector3(c.x + r, c.y, c.z));
                        atoms.push(new Vector3(c.x - r, c.y, c.z));
                        atoms.push(new Vector3(c.x, c.y + r, c.z));
                        atoms.push(new Vector3(c.x, c.y - r, c.z));
                        atoms.push(new Vector3(c.x, c.y, c.z + r));
                        atoms.push(new Vector3(c.x, c.y, c.z - r));
                    } else {
                        atoms.push(c);
                    }
                }
            });
            tmp = getExtent(atoms);
            allatoms = atoms;
            alltmp = tmp;

        }
        else {
            allatoms = this.getAtomsFromSel({});
            alltmp = getExtent(allatoms);
        }

        // use selection for center
        var center = new Vector3(tmp[2][0], tmp[2][1], tmp[2][2]);

        // but all for bounding box
        var x = alltmp[1][0] - alltmp[0][0], y = alltmp[1][1] -
            alltmp[0][1], z = alltmp[1][2] - alltmp[0][2];

        var maxD = Math.hypot(x, y, z);
        if (maxD < 5)
            maxD = 5;

        // use full bounding box for slab/fog
        this.slabNear = -maxD / 1.9;
        this.slabFar = maxD / 2;

        // for zoom, use selection box
        x = tmp[1][0] - tmp[0][0];
        y = tmp[1][1] - tmp[0][1];
        z = tmp[1][2] - tmp[0][2];
        maxD = Math.hypot(x, y, z);
        if (maxD < 5)
            maxD = 5;

        //find the farthest atom from center to get max distance needed for view
        var maxDsq = 25;
        for (var i = 0; i < atoms.length; i++) {
            if (atoms[i]) {
                var dsq = center.distanceToSquared(atoms[i] as XYZ);
                if (dsq > maxDsq)
                    maxDsq = dsq;
            }
        }

        maxD = Math.sqrt(maxDsq) * 2;
        var finalpos = center.clone().multiplyScalar(-1);
        if (animationDuration > 0) {
            this.animateMotion(animationDuration, fixedPath,
                finalpos,
                this.rotationGroup.position.z,
                this.rotationGroup.quaternion,
                this.lookingAt);
        } else { //no animation
            this.modelGroup.position = finalpos;
            this.show();
        }
        return this;
    };

    /**
     * Zoom to the center of an atom selection and adjust the clipping slab to include all atoms.
     * An empty selection object selects the whole scene, including shapes, and uses a wider finite slab.
     *
     * @param {AtomSelectionSpec}
     *            [sel] - Selection specification specifying model and atom
     *            properties to select. Default: all atoms in viewer
     * @param {number}
     *            [animationDuration] - an optional parameter that denotes
     *            the duration of a zoom animation
     * @param {Boolean} [fixedPath] - if true animation is constrained to
     *      requested motion, overriding updates that happen during the animation         *
      * @example


          $3Dmol.get('data/1fas.pqr', function(data){
              viewer.addModel(data, "pqr");
          viewer.zoomTo();
              $3Dmol.get("data/1fas.cube",function(volumedata){
                  viewer.addSurface($3Dmol.SurfaceType.VDW, {
                      opacity:0.85,
                      voldata: new $3Dmol.VolumeData(volumedata, "cube"),
                      volscheme: new $3Dmol.Gradient.Sinebow($3Dmol.getPropertyRange(viewer.selectedAtoms(),'charge'))
                  },{});

              viewer.render();
              });
            });
     */
    public zoomTo(sel: AtomSelectionSpec = {}, animationDuration: number = 0, fixedPath: boolean = false) {
        let atoms = this.getAtomsFromSel(sel);
        let atombox = getExtent(atoms);
        let allatoms = atoms;
        let allbox = atombox;

        if (isEmptyObject(sel)) {
            //include shapes when zooming to full scene
            //TODO: figure out a good way to specify shapes as part of a selection
            let natoms = atoms && atoms.length;
            this.shapes.forEach((shape) => {
                if (shape && shape.boundingSphere) {
                    if (shape.boundingSphere.box) {
                        let box = shape.boundingSphere.box;
                        atoms.push(new Vector3(box.min.x, box.min.y, box.min.z));
                        atoms.push(new Vector3(box.max.x, box.max.y, box.max.z));
                    } else if (shape.boundingSphere.center) {
                        var c = shape.boundingSphere.center;
                        var r = shape.boundingSphere.radius;
                        if (r > 0) {
                            //make sure full shape is visible
                            atoms.push(new Vector3(c.x + r, c.y, c.z));
                            atoms.push(new Vector3(c.x - r, c.y, c.z));
                            atoms.push(new Vector3(c.x, c.y + r, c.z));
                            atoms.push(new Vector3(c.x, c.y - r, c.z));
                            atoms.push(new Vector3(c.x, c.y, c.z + r));
                            atoms.push(new Vector3(c.x, c.y, c.z - r));
                        } else {
                            atoms.push(c);
                        }
                    }
                }
            });
            allbox = getExtent(atoms);
            if (!natoms) { //if no atoms, use shapes for center
                for (let i = 0; i < 3; i++) { //center of bounding box
                    atombox[2][i] = (allbox[0][i] + allbox[1][i]) / 2;
                }
            }
        } else { //include all atoms in slab calculation
            allatoms = this.getAtomsFromSel({});
            allbox = getExtent(allatoms);
        }

        // use selection for center
        var center = new Vector3(atombox[2][0], atombox[2][1], atombox[2][2]);

        // keep at least this much space in view
        var MAXD = this.config.minimumZoomToDistance || 5;

        const atomRadius = (atom: AtomSpec) => {
            const model = atom.model !== undefined ? this.models[atom.model] : undefined;
            return model ? model.getAtomRadius(atom) : 0;
        };

        // Enclose the visual surface of each atom, not just its center. Shape points
        // have no model and contribute only their coordinates.
        var maxExtent = MAXD;
        var maxRadius = 0;
        for (var i = 0; i < atoms.length; i++) {
            var atom = atoms[i];
            if (!atom) continue;
            var radius = atomRadius(atom);
            if (radius > maxRadius)
                maxRadius = radius;
            var extent = Math.sqrt(center.distanceToSquared(atom as XYZ)) + radius;
            if (extent > maxExtent)
                maxExtent = extent;
        }

        // When zooming to a subset, slab/fog still encloses all atoms' visual radii.
        var slabMaxRadius = maxRadius;
        if (allatoms !== atoms) {
            for (var i = 0; i < allatoms.length; i++) {
                var a = allatoms[i];
                if (!a) continue;
                var r = atomRadius(a);
                if (r > slabMaxRadius)
                    slabMaxRadius = r;
            }
        }

        // but all for bounding box; radii can extend past atom centers
        var x = allbox[1][0] - allbox[0][0], y = allbox[1][1]
            - allbox[0][1], z = allbox[1][2] - allbox[0][2];

        var maxD = Math.hypot(x, y, z);
        if (maxD < 5)
            maxD = 5;
        maxD += 2 * slabMaxRadius;

        // use full bounding box for slab/fog
        this.slabNear = -maxD / 1.9;
        this.slabFar = maxD / 2;

        //if we are selecting everything, have ver permissive slab
        //can't do "infinity" size since this will break orthographic
        if (Object.keys(sel).length === 0) {
            this.slabNear = Math.min(-maxD * 2, -50);
            this.slabFar = Math.max(maxD * 2, 50);
        }

        maxD = maxExtent * 2;
        var finalpos = center.clone().multiplyScalar(-1);
        var finalz = -(maxD * 0.5
            / Math.tan(Math.PI / 180.0 * this.camera.fov / 2) - this.CAMERA_Z);

        finalz = this.adjustZoomToLimits(finalz);
        if (animationDuration > 0) {
            this.animateMotion(animationDuration, fixedPath,
                finalpos,
                finalz,
                this.rotationGroup.quaternion,
                this.lookingAt);
        } else {
            this.modelGroup.position = finalpos;
            this.rotationGroup.position.z = finalz;
            this.show();
        }
        return this;

    };

    /**
     * Set slab of view (contents outside of slab are clipped).
     * Must call render to update.
     *
     * @param {number} near near clipping plane distance
     * @param {number} far far clipping plane distance
     */
    public setSlab(near: number, far: number) {
        this.slabNear = near;
        this.slabFar = far;
    };

    /**
     * Get slab of view (contents outside of slab are clipped).
     *
     * @return {Object}
     *      @property {number} near - near clipping plane distance
     *      @property {number} far - far clipping plane distance
     */
    public getSlab() {
        return { near: this.slabNear, far: this.slabFar };
    };

    /**
     * Add label to viewer
     *
     * @param {string}
     *            text - Label text
     * @param {LabelSpec}
     *            options - Label style specification
     * @param {AtomSelectionSpec}
     *            sel - Position at the selection's mean atom position, overriding options.position.
     * @param {boolean} noshow - if true, do not immediately display label - when adding multiple labels this is more efficient
     * @return {Label}
     *
     * @example
     *  $3Dmol.download("pdb:2EJ0",viewer,{},function(){

              viewer.addLabel("Aromatic", {position: {x:-6.89, y:0.75, z:0.35}, backgroundColor: 0x800080, backgroundOpacity: 0.8});
              viewer.addLabel("Label",{font:'sans-serif',fontSize:18,fontColor:'white',fontOpacity:1,borderThickness:1.0,
                                       borderColor:'red',borderOpacity:0.5,backgroundColor:'black',backgroundOpacity:0.5,
                                       position:{x:50.0,y:0.0,z:0.0},inFront:true,showBackground:true});
              viewer.setStyle({chain:'A'},{cross:{hidden:true}});
              viewer.setStyle({chain:'B'},{cross:{hidden:false,
                                                  linewidth:1.0,
                                                  colorscheme:'greenCarbon'}});
              viewer.setStyle({chain:'C'},{cross:{hidden:false,
                                                  linewidth:1.0,
                                                  radius:0.5}});
              viewer.setStyle({chain:'D'},{cross:{hidden:false,
                                                  linewidth:10.0}});
              viewer.setStyle({chain:'E'},{cross:{hidden:false,
                                                  linewidth:1.0,
                                                  color:'black'}});

              viewer.render();


            });

     */
    public addLabel(text: string, options: LabelSpec = {}, sel?: AtomSelectionSpec, noshow: boolean = false) {
        if (sel) {
            var extent = getExtent(this.getAtomsFromSel(sel));
            options.position = { x: extent[2][0], y: extent[2][1], z: extent[2][2] };
        }
        var label = new Label(text, options);
        label.setContext();
        this.modelGroup.add(label.sprite);
        this.labels.push(label);

        if (!noshow) this.show();
        return label;
    };



    /** Add residue labels.  This will generate one label per a
     * residue within the selected atoms.  The label will be at the
     * centroid of the atoms and styled according to the passed style.
     * The label text will be [resn][resi]
     *
     * @param {AtomSelectionSpec} sel
     * @param {LabelSpec} style
     * @param {boolean} byframe - if true, create labels for every individual frame, not just current
     * @return {Label[]} The newly created labels.
     *
     * @example
         $3Dmol.download("mmtf:2ll5",viewer,{},function(){
              viewer.setStyle({stick:{radius:0.15},cartoon:{}});
              viewer.addResLabels({hetflag:false}, {font: 'Arial', fontColor:'black',showBackground:false, screenOffset: {x:0,y:0}});
              viewer.zoomTo();
              viewer.render();
            });
     */
    public addResLabels(sel: AtomSelectionSpec, style: LabelSpec, byframe: boolean = false) {
        let start = this.labels.length;
        this.applyToModels("addResLabels", sel, style, byframe);
        this.show();
        return this.labels.slice(start);
    };

    /** Add property labels.  This will generate one label per a selected
     * atom at the atom's coordinates with the property value as the label text.
     *
     * @param {string} prop - property name
     * @param {AtomSelectionSpec} sel
     * @param {LabelSpec} style
     *
     * * @example
         $3Dmol.download("cid:5291",viewer,{},function(){
              viewer.setStyle({stick: {radius:.2}});
              viewer.addPropertyLabels("index",{not:{elem:'H'}}, {fontColor:'black',font: 'sans-serif', fontSize: 28, showBackground:false,alignment:'center'});
              viewer.zoomTo();
              viewer.render();
            });
     */
    public addPropertyLabels(prop: string, sel: AtomSelectionSpec, style: LabelSpec) {
        this.applyToModels("addPropertyLabels", prop, sel, style);
        this.show();
        return this;
    };

    /**
     * Remove label from viewer
     *
     * @param {Label} label - $3Dmol label
     *
     * @example // Remove labels created in
     $3Dmol.download("pdb:2EJ0",viewer,{},function(){
              var toremove = viewer.addLabel("Aromatic", {position: {x:-6.89, y:0.75, z:0.35}, backgroundColor: 0x800080, backgroundOpacity: 0.8});
              viewer.addLabel("Label",{font:'sans-serif',fontSize:18,fontColor:'white',fontOpacity:1,borderThickness:1.0,
                                       borderColor:'red',borderOpacity:0.5,backgroundColor:'black',backgroundOpacity:0.5,
                                       position:{x:50.0,y:0.0,z:0.0},inFront:true,showBackground:true});
              viewer.removeLabel(toremove);
              viewer.render();


            });

     */
    public removeLabel(label: Label) {
        return this.removeLabels([label]);
    };

    /**
     * Remove the supplied labels in one batch and redraw once. Labels not owned
     * by this viewer are ignored; duplicate entries are removed only once.
     *
     * @param {Label[]} labels - labels to remove
     * @return {GLViewer} this viewer
     */
    public removeLabels(labels: readonly Label[]) {
        if (!labels.length) return this;
        const requested = new Set(labels);
        const removed = new Set<Label>();
        let retained = 0;
        // Compact in one pass, preserving order and the array shared with linked
        // viewers instead of searching and splicing for each requested label.
        for (const label of this.labels) {
            if (requested.has(label)) removed.add(label);
            else this.labels[retained++] = label;
        }
        this.labels.length = retained;
        for (const label of removed) {
            this.modelGroup.remove(label.sprite);
            label.dispose();
        }
        if (removed.size) this.show();
        return this;
    };

    /**
     * Remove all labels from viewer
     *
     *         @example
    $3Dmol.download("pdb:1ubq",viewer,{},function(){

           viewer.addResLabels();
           viewer.setStyle({},{stick:{}});
           viewer.render( ); //show labels

           viewer.removeAllLabels();
           viewer.render(); //hide labels
    });
     */
    public removeAllLabels() {
        for (var i = 0; i < this.labels.length; i++) {
            if (this.labels[i] && this.labels[i].sprite) {
                this.modelGroup.remove(this.labels[i].sprite);
            }
        }
        this.labels.splice(0, this.labels.length); //don't overwrite in case linked
        this.show();
        return this;
    };

    /**
     * Hide all labels in viewer
     *
     *         @example
    $3Dmol.download("pdb:1ubq",viewer,{},function(){

           viewer.addResLabels();
           viewer.setStyle({},{stick:{}});
           viewer.render( ); //show labels

           viewer.hideAllLabels();
           viewer.render(); //hide labels
    });
     */
    public hideAllLabels() {
        for (var i = 0; i < this.labels.length; i++) {
            if (this.labels[i]) {
                this.labels[i].hide();
            }
        }
        this.show();
        return this;
    };

    /**
     * Show all labels in viewer
     *
     *         @example
    $3Dmol.download("pdb:1ubq",viewer,{},function(){

           viewer.addLabel("Hello World",{position:{x:10,y:0,z:0},backgroundColor: "blue",useScreen: true, fontSize: 64})
           viewer.setStyle({},{stick:{}});
           viewer.render( ); //show labels

           viewer.hideAllLabels();
           viewer.showAllLabels();
           viewer.render(); //hide labels
    });
     */
    public showAllLabels() {
        for (var i = 0; i < this.labels.length; i++) {
            if (this.labels[i]) {
                this.labels[i].show();
            }
        }
        this.show();
        return this;
    };

    // Modify label style
    /**
     * Modify existing label's style
     *
     * @param {Label} label - $3Dmol label
     * @param {LabelSpec}
     *            stylespec - Label style specification
     * @return {Label}
     */
    public setLabelStyle(label: Label, stylespec: LabelSpec) {
        this.modelGroup.remove(label.sprite);
        label.dispose();
        label.stylespec = stylespec;
        label.setContext();
        this.modelGroup.add(label.sprite);
        this.show();
        return label;

    };

    // Change label text
    /**
     * Modify existing label's text
     *
     * @param {Label}  label - $3Dmol label
     * @param {String}
     *            text - Label text
     * @return {Label}
     */
    public setLabelText(label: Label, text: string) {
        this.modelGroup.remove(label.sprite);
        label.dispose();
        label.text = text;
        label.setContext();
        this.modelGroup.add(label.sprite);
        this.show();
        return label;

    };

    /**
     * Add shape object to viewer
     * @see {GLShape}
     *
     * @param {ShapeSpec} shapeSpec - style specification for the shape
     * @return {GLShape}
     */
    public addShape(shapeSpec: ShapeSpec) {
        shapeSpec = shapeSpec || {};
        var shape = new GLShape(shapeSpec);
        shape.shapePosition = this.shapes.length;
        this.shapes.push(shape);

        return shape;
    };

    /**
     * Remove shape object from viewer
     *
     * @param {GLShape} shape - Reference to shape object to remove
     */
    public removeShape(shape: GLShape | GLVolumetricRender) {
        if (!shape)
            return this;
        shape.removegl(this.modelGroup);
        delete this.shapes[shape.shapePosition];
        // clear off back of model array
        while (this.shapes.length > 0
            && typeof (this.shapes[this.shapes.length - 1]) === "undefined")
            this.shapes.pop();
        return this;
    };

    /**
     * Remove all shape objects from viewer
     */
    public removeAllShapes() {
        for (var i = 0; i < this.shapes.length; i++) {
            var shape = this.shapes[i];
            if (shape) shape.removegl(this.modelGroup);
        }
        this.shapes.splice(0, this.shapes.length);
        return this;
    };

    // Numeric coordinate triples are positions; other objects select atoms.
    private getSelectionCenter(spec?: AtomSelectionSpec | XYZ): XYZ | undefined {
        // Let GLShape apply its own defaults when a position was omitted.
        if (spec == null) return undefined;
        if (typeof spec.x === "number" && typeof spec.y === "number" && typeof spec.z === "number")
            return spec as XYZ;
        var atoms = this.getAtomsFromSel(spec);
        if (atoms.length == 0)
            return { x: 0, y: 0, z: 0 };

        var extent = getExtent(atoms);
        return { x: extent[0][0] + (extent[1][0] - extent[0][0]) / 2, y: extent[0][1] + (extent[1][1] - extent[0][1]) / 2, z: extent[0][2] + (extent[1][2] - extent[0][2]) / 2 };
    };

    /**
     * Create and add sphere shape. This method provides a shorthand
     * way to create a spherical shape object
     *
     * @param {SphereSpec} spec - Sphere shape style specification
     * @return {GLShape}
     @example

     viewer.addSphere({center:{x:0,y:0,z:0},radius:10.0,color:'red'});

     viewer.render();
     */
    public addSphere(spec: SphereSpec) {
        spec = spec || {};

        spec.center = this.getSelectionCenter(spec.center);

        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        s.addSphere(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended
        return s;
    };

    /**
     * Create and add box shape. This method provides a shorthand
     * way to create a box shape object
     *
     * @param {BoxSpec} spec - Box shape style specification
     * @return {GLShape}
     @example

     viewer.addLine({color:'red',start:{x:0,y:0,z:0},end:{x:5,y:0,z:0}});
     viewer.addLine({color:'blue',start:{x:0,y:0,z:0},end:{x:0,y:5,z:0}});
     viewer.addLine({color:'green',start:{x:0,y:0,z:0},end:{x:0,y:0,z:5}});

     viewer.addBox({center:{x:0,y:0,z:0},dimensions: {w:3,h:4,d:2},color:'magenta'});
     viewer.zoomTo();
     viewer.rotate(45, {x:1,y:1,z:1});
     viewer.render();
     */
    public addBox(spec: BoxSpec = {}) {

        if (spec.corner != undefined) {
            spec.corner = this.getSelectionCenter(spec.corner);
        }
        if (spec.center != undefined) {
            spec.center = this.getSelectionCenter(spec.center);
        }

        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        s.addBox(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    };

    /**
     * Create and add arrow shape
     *
     * @param {ArrowSpec} spec - Style specification
     * @return {GLShape}
     @example
    $3Dmol.download("pdb:4DM7",viewer,{},function(){

              viewer.setBackgroundColor(0xffffffff);
              viewer.addArrow({
                  start: {x:-10.0, y:0.0, z:0.0},
                  end: {x:0.0, y:-10.0, z:0.0},
                  radius: 1.0,
                  radiusRadio:1.0,
                  mid:1.0,
                  clickable:true,
                  callback:function(){
                      this.color.setHex(0xFF0000FF);
                      viewer.render( );
                  }
              });
              viewer.render();
            });
     */
    public addArrow(spec: ArrowSpec = {}) {

        spec.start = this.getSelectionCenter(spec.start);
        spec.end = this.getSelectionCenter(spec.end);

        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        s.addArrow(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    };

    /**
     * Create and add cylinder shape
     *
     * @param {CylinderSpec} spec - Style specification
     * @return {GLShape}

      @example
     viewer.setBackgroundColor(0xffffffff);
          viewer.addCylinder({start:{x:0.0,y:0.0,z:0.0},
                              end:{x:10.0,y:0.0,z:0.0},
                              radius:1.0,
                              fromCap:1,
                              toCap:2,
                              color:'red',
                              hoverable:true,
                              clickable:true,
                              callback:function(){ this.color.setHex(0x00FFFF00);viewer.render( );},
                              hover_callback: function(){ viewer.render( );},
                              unhover_callback: function(){ this.color.setHex(0xFF000000);viewer.render( );}
                             });
          viewer.addCylinder({start:{x:0.0,y:2.0,z:0.0},
                              end:{x:0.0,y:10.0,z:0.0},
                              radius:0.5,
                              fromCap:false,
                              toCap:true,
                              color:'teal'});
          viewer.addCylinder({start:{x:15.0,y:0.0,z:0.0},
                              end:{x:20.0,y:0.0,z:0.0},
                              radius:1.0,
                              color:'black',
                              fromCap:false,
                              toCap:false});
          viewer.render();
     */
    public addCylinder(spec: CylinderSpec = {}) {

        spec.start = this.getSelectionCenter(spec.start);
        spec.end = this.getSelectionCenter(spec.end);

        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        if (spec.dashed)
            s.addDashedCylinder(spec);
        else
            s.addCylinder(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    };

    /**
     * Create and add Curve shape
     *
     * @param {CurveSpec} spec - Style specification
     * @return {GLShape}

     @example
          viewer.addCurve({points: [{x:0.0,y:0.0,z:0.0}, {x:5.0,y:3.0,z:0.0}, {x:5.0,y:7.0,z:0.0}, {x:0.0,y:10.0,z:0.0}],
                              radius:0.5,
                              smooth: 10,
                              fromArrow:false,
                              toArrow: true,
                              color:'orange',
                              });
          viewer.addCurve({points: [{x:-1,y:0.0,z:0.0}, {x:-5.0,y:5.0,z:0.0}, {x:-2,y:10.0,z:0.0}],
                              radius:1,
                              fromArrow:true,
                              toArrow: false,
                              color:'purple',
                              });
          viewer.zoomTo();
          viewer.render();
     */
    public addCurve(spec: CurveSpec = {}) {
        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        s.addCurve(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    };


    /**
     * Create and add line shape
     *
     * @param {LineSpec} spec - Style specification, can specify dashed, dashLength, and gapLength
     * @return {GLShape}
     @example
     $3Dmol.download("pdb:2ABJ",viewer,{},function(){

              viewer.setViewStyle({style:"outline"});
              viewer.setStyle({chain:'A'},{sphere:{hidden:true}});
              viewer.setStyle({chain:'D'},{sphere:{radius:3.0}});
              viewer.setStyle({chain:'G'},{sphere:{colorscheme:'greenCarbon'}});
              viewer.setStyle({chain:'J'},{sphere:{color:'blue'}});
              viewer.addLine({dashed:true,start:{x:0,y:0,z:0},end:{x:100,y:100,z:100}});
              viewer.render();
          });

     */
    public addLine(spec: LineSpec = {}) {

        spec.start = this.getSelectionCenter(spec.start);
        spec.end = this.getSelectionCenter(spec.end);

        spec.wireframe = true;
        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        if (spec.dashed)
            s = this.addLineDashed(spec, s);
        else
            s.addLine(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    };


    /**
     * Create and add unit cell visualization.
     *
     * @param {GLModel|number} model - Model with unit cell information (e.g., pdb derived).  If omitted uses most recently added model.
     * @param {UnitCellStyleSpec} spec - visualization style
       @example

            $3Dmol.get('data/1jpy.cif', function(data) {
              let m = viewer.addModel(data);
              viewer.addUnitCell(m, {box:{color:'purple'},alabel:'X',blabel:'Y',clabel:'Z',alabelstyle: {fontColor: 'black',backgroundColor:'white',inFront:true,fontSize:40},astyle:{color:'darkred', radius:5,midpos: -10}});
              viewer.zoomTo();
              viewer.render();
    });
     */
    public addUnitCell(model?: GLModel | number, spec?: UnitCellStyleSpec) {
        model = this.getModel(model);
        spec = spec || { alabel: 'a', blabel: 'b', clabel: 'c' };

        spec.box = spec.box || {};
        spec.astyle = spec.astyle || { color: 'red', radius: 0.1, midpos: -1 };
        spec.bstyle = spec.bstyle || { color: 'green', radius: 0.1, midpos: -1 };
        spec.cstyle = spec.cstyle || { color: 'blue', radius: 0.1, midpos: -1 };
        spec.alabelstyle = spec.alabelstyle || { fontColor: 'red', showBackground: false, alignment: 'center', inFront: false };
        spec.blabelstyle = spec.blabelstyle || { fontColor: 'green', showBackground: false, alignment: 'center', inFront: false };
        spec.clabelstyle = spec.clabelstyle || { fontColor: 'blue', showBackground: false, alignment: 'center', inFront: false };

        //clear any previous box
        if (model.unitCellObjects) {
            this.removeUnitCell(model);
        }
        model.unitCellObjects = { shapes: [], labels: [] };
        //calculate points
        var data = model.getCrystData();
        var matrix = null;
        if (data) {

            if (data.matrix) {
                matrix = data.matrix;
            } else {
                var a = data.a, b = data.b, c = data.c, alpha = data.alpha, beta = data.beta, gamma = data.gamma;
                alpha = alpha * Math.PI / 180.0;
                beta = beta * Math.PI / 180.0;
                gamma = gamma * Math.PI / 180.0;

                var u, v, w;

                u = Math.cos(beta);
                v = (Math.cos(alpha) - Math.cos(beta) * Math.cos(gamma)) / Math.sin(gamma);
                w = Math.sqrt(Math.max(0, 1 - u * u - v * v));

                matrix = new Matrix3(a, b * Math.cos(gamma), c * u,
                    0, b * Math.sin(gamma), c * v,
                    0, 0, c * w);
            }

            var points = [new Vector3(0, 0, 0),
            new Vector3(1, 0, 0),
            new Vector3(0, 1, 0),
            new Vector3(0, 0, 1),
            new Vector3(1, 1, 0),
            new Vector3(0, 1, 1),
            new Vector3(1, 0, 1),
            new Vector3(1, 1, 1)];

            // console.log('Matrix4', data.matrix4, data.matrix);
            if (data.matrix4) {
                for (let i = 0; i < points.length; i++) {
                    if (data.size) points[i].multiplyVectors(points[i], data.size); //matrix is for unit vectors, not whole box
                    points[i] = points[i].applyMatrix4(data.matrix4);
                }
            } else {
                for (let i = 0; i < points.length; i++) {
                    points[i] = points[i].applyMatrix3(matrix);
                }
            }

            //draw box
            if (spec.box && !spec.box.hidden) {
                spec.box.wireframe = true;
                var s = new GLShape(spec.box);
                s.shapePosition = this.shapes.length;

                s.addLine({ start: points[0], end: points[1] });
                s.addLine({ start: points[0], end: points[2] });
                s.addLine({ start: points[1], end: points[4] });
                s.addLine({ start: points[2], end: points[4] });

                s.addLine({ start: points[0], end: points[3] });
                s.addLine({ start: points[3], end: points[5] });
                s.addLine({ start: points[2], end: points[5] });

                s.addLine({ start: points[1], end: points[6] });
                s.addLine({ start: points[4], end: points[7] });
                s.addLine({ start: points[6], end: points[7] });

                s.addLine({ start: points[3], end: points[6] });
                s.addLine({ start: points[5], end: points[7] });

                this.shapes.push(s);
                model.unitCellObjects.shapes.push(s);
                s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended
            }

            //draw arrows
            if (!spec.astyle.hidden) {
                spec.astyle.start = points[0];
                spec.astyle.end = points[1];
                let arrow = this.addArrow(spec.astyle);
                model.unitCellObjects.shapes.push(arrow);
            }

            if (!spec.bstyle.hidden) {
                spec.bstyle.start = points[0];
                spec.bstyle.end = points[2];
                let arrow = this.addArrow(spec.bstyle);
                model.unitCellObjects.shapes.push(arrow);
            }

            if (!spec.cstyle.hidden) {
                spec.cstyle.start = points[0];
                spec.cstyle.end = points[3];
                let arrow = this.addArrow(spec.cstyle);
                model.unitCellObjects.shapes.push(arrow);
            }

            if (spec.alabel) {
                spec.alabelstyle.position = points[1];
                let label = this.addLabel(spec.alabel, spec.alabelstyle);
                model.unitCellObjects.labels.push(label);

            }
            if (spec.blabel) {
                spec.blabelstyle.position = points[2];
                let label = this.addLabel(spec.blabel, spec.blabelstyle);
                model.unitCellObjects.labels.push(label);
            }
            if (spec.clabel) {
                spec.clabelstyle.position = points[3];
                let label = this.addLabel(spec.clabel, spec.clabelstyle);
                model.unitCellObjects.labels.push(label);
            }

        }

    };

    /**
    * Remove unit cell visualization from model.
    *
    * @param {GLModel|number} model - Model with unit cell information (e.g., pdb derived).  If omitted uses most recently added model.
      @example
           $3Dmol.get('data/icsd_200866.cif', function(data) {
             let m = viewer.addModel(data);
             viewer.setStyle({sphere:{}})
             viewer.addUnitCell();
             viewer.zoomTo();
             viewer.removeUnitCell();
             viewer.render();
       });
    */
    public removeUnitCell(model?: GLModel | number) {
        model = this.getModel(model);
        if (model.unitCellObjects) {
            let viewer = this;
            model.unitCellObjects.shapes.forEach(function (s) { viewer.removeShape(s); });
            model.unitCellObjects.labels.forEach(function (l) { viewer.removeLabel(l); });
        }
        delete model.unitCellObjects;
    };

    /**
    * Replicate atoms in model to form a super cell of the specified dimensions.
    * Original cell will be centered as much as possible.
    *
    * @param {integer} A - number of times to replicate cell in X dimension.
    * @param {integer} B - number of times to replicate cell in Y dimension.  If absent, X value is used.
    * @param {integer} C - number of times to replicate cell in Z dimension.  If absent, Y value is used.
    * @param {GLModel|number} model - Model with unit cell information (e.g., pdb derived).  If omitted uses most recently added model.
    * @param {boolean} addBonds - Create bonds between unit cells based on distances.
    * @param {boolean} prune - Keep only atoms that are within the original unit cell (i.e., on edges).  Alternatively, call replicateUnitCell(1).
      @example
           $3Dmol.get('data/icsd_200866.cif', function(data) {
             let m = viewer.addModel(data);
             viewer.setStyle({sphere:{scale:.25}})
             viewer.addUnitCell();
             viewer.zoomTo();
             viewer.replicateUnitCell(3,2,1,m);
             viewer.render();
       });
    */
    public replicateUnitCell(A: number = 3, B: number = A, C: number = B, model?: GLModel | number, addBonds?: boolean, prune?) {
        model = this.getModel(model);
        let cryst = model.getCrystData();
        if (cryst) {
            const atoms = model.selectedAtoms({});
            const matrix = cryst.matrix;
            let makeoff = function (I) {
                //alternate around zero: 1,-1,2,-2...
                if (I % 2 == 0) return -I / 2;
                else return Math.ceil(I / 2);
            };

            if (A <= 1 && B <= 1 && C <= 1) {
                prune = true;
                A = B = C = 3;
            }

            let omitPosition = function (x, y, z) { return false; };
            if (prune) {
                const invmatrix = new Matrix3().getInverse3(matrix);
                omitPosition = function (x, y, z) {
                    //must reside within unit cell
                    let pos = new Vector3(x, y, z).applyMatrix3(invmatrix);
                    if (pos.x > -0.0001 && pos.x < 1.0001 &&
                        pos.y > -0.0001 && pos.y < 1.0001 &&
                        pos.z > -0.0001 && pos.z < 1.0001) {
                        return false;
                    } else {
                        return true;
                    }
                }

            }

            for (let i = 0; i < A; i++) {
                for (let j = 0; j < B; j++) {
                    for (let k = 0; k < C; k++) {
                        if (i == 0 && j == 0 && k == 0) continue; //actual unit cell
                        let offset = new Vector3(makeoff(i), makeoff(j), makeoff(k));
                        offset.applyMatrix3(matrix);

                        let newatoms = [];
                        for (let a = 0; a < atoms.length; a++) {
                            let newx = atoms[a].x + offset.x,
                                newy = atoms[a].y + offset.y,
                                newz = atoms[a].z + offset.z;
                            if (omitPosition(newx, newy, newz)) {
                                continue;
                            }
                            let newAtom: any = {};
                            for (let p in atoms[a]) {
                                newAtom[p] = atoms[a][p];
                            }
                            newAtom.x = newx;
                            newAtom.y = newy;
                            newAtom.z = newz;
                            newatoms.push(newAtom);
                        }
                        model.addAtoms(newatoms);
                    }
                }
            }

            if (addBonds) {
                model.assignBonds();
            }
        }
    };

    /** Add dashed line to shape */
    public addLineDashed(spec: CylinderSpec, s: GLShape) {
        spec.dashLength = spec.dashLength || 0.5;
        spec.gapLength = spec.gapLength || 0.5;

        var p1: Vector3;
        if (!spec.start) {
            p1 = new Vector3(0, 0, 0);
        } else {
            p1 = new Vector3(spec.start.x || 0,
                spec.start.y || 0, spec.start.z || 0);
        }

        var p2: Vector3;
        if (!spec.end) p2 = new Vector3(3, 0, 0);
        else p2 = new Vector3(spec.end.x, spec.end.y || 0, spec.end.z || 0);

        var dir = new Vector3();
        var dash = new Vector3();
        var gap = new Vector3();
        var length, dashAmt, gapAmt;
        var temp = p1.clone();
        var drawn = 0;

        dir.subVectors(p2, p1);
        length = dir.length();
        dir.normalize();
        dash = dir.clone();
        gap = dir.clone();
        dash.multiplyScalar(spec.dashLength);
        gap.multiplyScalar(spec.gapLength);
        dashAmt = dash.length();
        gapAmt = gap.length();

        while (drawn < length) {
            if ((drawn + dashAmt) > length) {
                s.addLine({ start: p1, end: p2 });
                break;
            }
            temp.addVectors(p1, dash);
            s.addLine({ start: p1, end: temp });
            p1 = temp.clone();
            drawn += dashAmt;

            temp.addVectors(p1, gap);
            p1 = temp.clone();
            drawn += gapAmt;
        }
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    }

    /**
     * Add custom shape component from user supplied function
     *
     * @param {CustomShapeSpec} spec - Style specification
     * @return {GLShape}
     @example
     function triangle(viewer) {
        var vertices = [];
        var normals = [];
        var colors = [];
        var r = 20;
        //triangle
        vertices.push(new $3Dmol.Vector3(0,0,0));
        vertices.push(new $3Dmol.Vector3(r,0,0));
        vertices.push(new $3Dmol.Vector3(0,r,0));

        normals.push(new $3Dmol.Vector3(0,0,1));
        normals.push(new $3Dmol.Vector3(0,0,1));
        normals.push(new $3Dmol.Vector3(0,0,1));

        colors.push({r:1,g:0,b:0});
        colors.push({r:0,g:1,b:0});
        colors.push({r:0,g:0,b:1});

        var faces = [ 0,1,2 ];

        var spec = {vertexArr:vertices, normalArr: normals, faceArr:faces,color:colors};
        viewer.addCustom(spec);
    }
    triangle(viewer);
    viewer.render();
     */
    public addCustom(spec: CustomShapeSpec) {
        spec = spec || {};
        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        s.addCustom(spec);
        this.shapes.push(s);
        s.finalize(); //finalize shape for memory efficiency, assume shape won't be extended

        return s;
    };

    /**
     * Construct an isosurface from volumetric data in the specified format.
     * If spec includes transferfn, create a volumetric renderer instead.
     * @param {string|ArrayBuffer|Uint8Array|Int8Array} data - Input file contents
     * @param {String} format - Input file format
     * @param {VolumetricRendererSpec|IsoSurfaceSpec} spec - Shape style specification
     * @return {GLShape|GLVolumetricRender}
     *
     * @example


    $3Dmol.get('data/bohr.cube', function(data) {

    viewer.addVolumetricData(data, "cube", {isoval: -0.01, color: "red", opacity: 0.95});
    viewer.setStyle({cartoon:{},stick:{}});
    viewer.zoomTo();
    viewer.render();
    });


     */
    public addVolumetricData(data, format: string, spec: VolumetricRendererSpec | IsoSurfaceSpec = {}) {

        var voldata = new VolumeData(data, format);
        if (spec.hasOwnProperty('transferfn')) { //volumetric rendering
            return this.addVolumetricRender(voldata, spec as VolumetricRendererSpec);
        } else {
            return this.addIsosurface(voldata, spec as IsoSurfaceSpec);
        }
    };

    /**
     * Construct isosurface from volumetric data.  This is more flexible
    * than addVolumetricData, but can not be used with py3Dmol.
     * @param {VolumeData} data - volumetric data
     * @param {IsoSurfaceSpec} spec - Shape style specification
     * @return {GLShape}
     *
     @example
     $3Dmol.get('../test_structs/benzene-homo.cube', function(data){
              var voldata = new $3Dmol.VolumeData(data, "cube");
              viewer.addIsosurface(voldata, {isoval: 0.01,
                                             color: "blue"});
              viewer.addIsosurface(voldata, {isoval: -0.01,
                                             color: "red"});
              viewer.zoomTo();
              viewer.render();
            });
     */
    public addIsosurface(data, spec: IsoSurfaceSpec = {}, callback?) {
        var s = new GLShape(spec);
        s.shapePosition = this.shapes.length;
        s.addIsosurface(data, spec, callback, this);
        this.shapes.push(s);
        return s;
    };

    /**
     * Create volumetric renderer for volumetricData
     * @param {VolumeData} data - volumetric data
     * @param {VolumetricRendererSpec} spec - specification of volumetric render
     *
     * @return {GLVolumetricRender}
     *
     */
    public addVolumetricRender(data, spec: VolumetricRendererSpec) {
        spec = spec || {};
        var s = new GLVolumetricRender(data, spec, this);
        s.shapePosition = this.shapes.length;
        this.shapes.push(s);
        return s;
    };

    /**
     * Return true if volumetric rendering is supported (WebGL 2.0 required)
     *
     * @return {boolean}
     */
    public hasVolumetricRender() {
        return this.renderer.supportsVolumetric();
    };

    /**
     * Enable/disable fog for content far from the camera
     *
     * @param {boolean|FogSpec} fog - Enable or disable fog, or provide its start and end fractions.
     * 
     * @example
            $3Dmol.get('data/1jpy.cif', function(data) {
              let m = viewer.addModel(data);
              viewer.setStyle('stick');
              viewer.zoomTo({resn:'NAG',chain:'B'});
              viewer.enableFog({fogStart:.2,fogEnd:.6});
              viewer.render();
    });
     */
    public enableFog(fog: boolean | FogSpec) {
        if (fog) {
            this.scene.fog = new Fog(this.bgColor, 100, 200);
            this.config.disableFog = false;

            const f = fog as FogSpec;
            if (f.fogStart == undefined) this.fogStart = 0.4;
            else this.fogStart = f.fogStart;
            if (f.fogEnd == undefined) this.fogEnd = 1.0;
            else this.fogEnd = f.fogEnd;

        } else {
            this.config.disableFog = true;
            this.show();
        }
    };

    /**
     * Sets the atomlists of all models in the viewer to specified frame.
     * Shapes and labels can also be displayed by frame.
     * Indices wrap modulo the viewer's total frame count, so -1 selects its last
     * frame. Models, shapes and labels receive that resolved frame; models with
     * fewer frames wrap it to their own frame count. Fractional indices truncate
     * toward zero; non-finite values use frame zero.
     * The viewer's frame number updates immediately; await the returned promise
     * before rendering frames that require asynchronous loading.
     *
     * @param {number} framenum - frame index to use, starts at zero
     * @param {Object} options - {fast: true} replays the frame's coordinates into each model's
     *   existing geometry instead of rebuilding it (see GLModel.setFrame); off by default.
     *   Without fast, this refreshes geometry even when the selected frame has not changed.
     * @return {Promise<void>} Resolves when all models have selected or loaded the frame.
     * @example <caption>Await the selected frame before drawing frame-specific labels.</caption>
     * var pdb = [
     *   "MODEL        1",
     *   "HETATM    1  C1  LIG A   1      -0.600  -1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600  -1.500   0.000  1.00  0.00           O",
     *   "ENDMDL",
     *   "MODEL        2",
     *   "HETATM    1  C1  LIG A   1      -0.600   1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600   1.500   0.000  1.00  0.00           O",
     *   "ENDMDL"
     * ].join("\n");
     * viewer.addModelsAsFrames(pdb, "pdb");
     * viewer.setStyle({}, {stick: {radius: 0.25}, sphere: {scale: 0.3}});
     * viewer.addLabel("Frame 0", {
     *   frame: 0, useScreen: true, position: {x: 12, y: 20, z: 0},
     *   fontColor: "black", showBackground: false
     * });
     * viewer.addLabel("Frame 1 (selected with -1)", {
     *   frame: 1, useScreen: true, position: {x: 12, y: 20, z: 0},
     *   fontColor: "black", showBackground: false
     * });
     * (async function () {
     *   await viewer.setFrame(-1);
     *   viewer.zoomTo();
     *   viewer.render();
     * })();
     */
    public setFrame(framenum: number, options: { fast?: boolean } = {}) {
        // Resolve one shared timeline before updating local models and overlays,
        // so replaying getFrame() produces the same scene as the original request.
        const numFrames = this.getNumFrames();
        const requested = Number.isFinite(framenum) ? Math.trunc(framenum) : 0;
        this.viewer_frame = numFrames > 0 ? ((requested % numFrames) + numFrames) % numFrames : 0;
        return Promise.all(this.models.filter(Boolean).map(model => model.setFrame(this.viewer_frame, options)))
            .then(() => {});
    };

    /**
     * Gets the current viewer frame.
     *
     */
    public getFrame() {
        return this.viewer_frame;
    };

    /**
     * Returns the largest frame count across models and frame-specific shapes and labels.
     *
     * @return {number}
     */
    public getNumFrames(): number {
        var mostFrames = 0;
        for (let i = 0; i < this.models.length; i++) {
            if (this.models[i] && this.models[i].getNumFrames() > mostFrames) {
                mostFrames = this.models[i].getNumFrames();
            }
        }
        for (let i = 0; i < this.shapes.length; i++) {
            if (this.shapes[i] && this.shapes[i].frame !== undefined && this.shapes[i].frame >= mostFrames) {
                mostFrames = this.shapes[i].frame + 1;
            }
        }
        for (let i = 0; i < this.labels.length; i++) {
            if (this.labels[i] && this.labels[i].frame !== undefined && this.labels[i].frame >= mostFrames) {
                mostFrames = this.labels[i].frame + 1;
            }
        }
        return mostFrames;
    };

    public getNextModelId() {
        return this.models.length;
    }


    /**
     * Animate all models in viewer from their respective frames.
     * Frame-load failures are logged and stop only the affected animation.
     * @param {Object} [options={}] - Playback settings.
     * @param {number} [options.interval=100] - Target interval between frames in milliseconds.
     * @param {string} [options.loop="forward"] - "forward", "backward", or "backAndForth".
     * @param {number} [options.step=1] - Number of frames advanced per update.
     * @param {number} [options.startFrame=0] - Starting position in the playback sequence.
     * @param {number} [options.reps=0] - Number of repetitions; 0 repeats indefinitely.
     * @param {boolean} [options.fast=false] - Replay coordinates into existing geometry;
     * see {@link GLViewer#setFrame} for limitations.
     * By default, models with one frame are also refreshed so direct atom edits and dynamic
     * color functions take effect during playback.
     *
     */

    public animate(options) {
        if (this.destroyed) return this;
        this.incAnim();
        var interval = 100;
        var loop = "forward";
        var reps = Infinity;
        options = options || {};
        var frameOpts = { fast: !!options.fast };
        if (options.interval) {
            interval = options.interval;
        }
        if (options.loop) {
            loop = options.loop;
        }
        if (options.reps) {
            reps = options.reps;
        }
        var mostFrames = this.getNumFrames();
        var self = this;
        var currFrame = 0;
        if (options.startFrame) {
            currFrame = options.startFrame % mostFrames;
        }
        var inc = 1;
        if (options.step) {
            inc = options.step;
            reps /= inc;
        }
        var displayCount = 0;
        var displayMax = mostFrames * reps;
        var time = new Date();
        var resolve;
        var timer: PausableTimer;
        var stopOnError = function (error) {
            if (!self.animationTimers.has(timer)) return;
            timer.cancel();
            self.animationTimers.delete(timer);
            self.decAnim();
            console.warn("Unable to load animation frame.", error);
        };
        var display = function (direction) {
            if (!self.animationTimers.has(timer)) return;
            time = new Date();
            if (direction == "forward") {
                self.setFrame(currFrame, frameOpts)
                    .then(function () {
                        currFrame = (currFrame + inc) % mostFrames;
                        resolve();
                    }, stopOnError);
            }
            else if (direction == "backward") {
                self.setFrame((mostFrames - 1) - currFrame, frameOpts)
                    .then(function () {
                        currFrame = (currFrame + inc) % mostFrames;
                        resolve();
                    }, stopOnError);
            }
            else { //back and forth
                self.setFrame(currFrame, frameOpts)
                    .then(function () {
                        currFrame += inc;
                        inc *= (((currFrame % (mostFrames - 1)) == 0) ? -1 : 1);
                        resolve();
                    }, stopOnError);
            }
        };

        resolve = function () {
            // A stopped animation may still have a frame download in flight.
            if (!self.animationTimers.has(timer)) return;
            self.render();
            // Rendering can invoke callbacks that stop or replace this animation.
            if (!self.animationTimers.has(timer)) return;
            if (!self.getCanvas().isConnected) {
                //we no longer exist as part of the DOM
                self.stopAnimate();
            }
            else if (++displayCount >= displayMax || !self.isAnimated()) {
                timer.cancel();
                self.animationTimers.delete(timer);
                self.decAnim();
            }
            else {
                var newInterval = interval - (new Date().getTime() - time.getTime());
                newInterval = (newInterval > 0) ? newInterval : 0;
                var paused = timer.isPaused();
                timer.cancel();
                self.animationTimers.delete(timer);
                timer = new PausableTimer(display, newInterval, loop);
                if (paused) timer.pause();
                self.animationTimers.add(timer);
            }
        };

        timer = new PausableTimer(display, 0, loop);
        this.animationTimers.add(timer);
        return this;
    };

    /**
     * Stop animation of all models in viewer.
     * Camera motions continue and remain included in isAnimated().
     * Pending frame loads are not aborted, but cannot restart a stopped animation.
     */
    public stopAnimate() {
        // Only model animations are canceled; camera motions keep their own count.
        this.animated = Math.max(0, this.animated - this.animationTimers.size);
        this.animationTimers.forEach(function (timer: PausableTimer) { timer.cancel(); });
        this.animationTimers = new Set();
        return this;
    };

    /**
     * Pause animation of all models in viewer.
     * An in-flight frame may finish rendering; subsequent frames wait for resumeAnimate().
     */
    public pauseAnimate() {
        this.animationTimers.forEach(function (timer) { timer.pause(); });
        return this;
    };

    /**
     * Resume animation of all models in viewer
     */
    public resumeAnimate() {
        this.animationTimers.forEach(function (timer) { timer.resume(); });
        return this;
    };


    /**
     * Return true if viewer is currently being animated, false otherwise
     * @return {boolean}
     */
    public isAnimated() {
        return this.animated > 0;
    };


    //setup options dict
    private getModelOpt(options) {
        if (options && !options.defaultcolors) {
            options.defaultcolors = this.defaultcolors;
            options.cartoonQuality = options.cartoonQuality || this.config.cartoonQuality;
        } else if (typeof (options) === 'undefined') {
            options = { defaultcolors: this.defaultcolors, cartoonQuality: this.config.cartoonQuality };
        }
        return options;
    }
    /**
     * Parse molecular data and add a model to the viewer. This does not fetch a
     * URL; use {@link download}, {@link get}, or {@link getbin} to retrieve data.
     * Set styles and call render() to display the model. Without data, creates
     * an empty model that can be populated with {@link GLModel#addAtoms}.
     *
     * @param {string|ArrayBuffer|Uint8Array|Object} [data] - File contents or parser-specific input.
     * @param {string} [format] - Format key or filename (see {@link FileFormats}).
     * Specify the format explicitly when known; content-based guessing is limited.
     * @param {ParserOptionsSpec} [options] - Options supported by the selected parser.
     * @example


          viewer.setViewStyle({style:"outline"});
          $3Dmol.get('data/1fas.pqr', function(data){
              viewer.addModel(data, "pqr");
              $3Dmol.get("data/1fas.cube",function(volumedata){
                  viewer.addSurface($3Dmol.SurfaceType.VDW, {opacity:0.85,voldata: new $3Dmol.VolumeData(volumedata, "cube"), volscheme: new $3Dmol.Gradient.RWB(-10,10)},{});

              viewer.render();
              });
              viewer.zoomTo();
          });
     *
     * @return {GLModel}
     */
    public addModel(data?, format = "", options?) {
        options = this.getModelOpt(options);

        var m = new GLModel(this.models.length, options, this);
        m.addMolData(data, format, options);
        this.models.push(m);

        return m;
    };

    /**
     * Append the visible molecular objects from the saved PyMOL state as separate
     * models. Restore its view, background, supported atom representations, static
     * labels, distances and molecular surfaces. A recognized global transparency_mode
     * sets the viewer mode (0 or 2 to single, 1 to exact, 3 to weighted).
     * Missing or unknown modes preserve the current setting. Resolves after surfaces are ready.
     * For coordinates and atom styles alone, use addModel(data, "pse").
     * @param {ArrayBuffer|Uint8Array|string} data - PSE bytes or base64.
     * @returns {Promise} Newly added models, labels, shapes, surface IDs, and a list
     * of unsupported features encountered. See {@tutorial pymol_sessions}.
     */
    public async addPymolSession(data: ArrayBuffer | Uint8Array | string) {
        const parsed = PSE(data, {multimodel: true});
        const scene = parsed.pymol;
        const models = this.addParsedModels(parsed, this.getModelOpt(undefined));
        const labels: Label[] = [], shapes: GLShape[] = [], surfaces: number[] = [];
        const pending: Promise<number>[] = [];
        try {
            for (const model of models) {
                const atoms = model.selectedAtoms({});
                for (const atom of atoms) {
                    const props = atom.properties;
                    if (props?.pymolLabel) {
                        const position = {x: atom.x, y: atom.y, z: atom.z};
                        labels.push(this.addLabel(props.pymolLabel, {position, showBackground: false,
                            fontColor: props.pymolLabelColor ?? atom.color}, undefined, true));
                    }
                }
                for (const wireframe of [false, true]) {
                    const byOpacity = new Map<number, number[]>();
                    const palette: Record<string, ColorSpec> = {};
                    const prop = wireframe ? 'pymolMeshColor' : 'surfaceColor';
                    for (const atom of atoms) {
                        const props = atom.properties;
                        if (!(wireframe ? props?.pymolMesh : props?.pymolSurface)) continue;
                        const opacity = wireframe ? 1 : props.pymolSurfaceOpacity ?? 1;
                        if (!byOpacity.has(opacity)) byOpacity.set(opacity, []);
                        byOpacity.get(opacity).push(atom.index);
                        const color = wireframe ? props.pymolMeshColor : atom.surfaceColor;
                        if (typeof color === 'number') palette[color] = color;
                    }
                    for (const [opacity, indices] of byOpacity) {
                        const style = {opacity, wireframe, colorscheme: {prop, map: palette}};
                        const surface = this.addSurface(SurfaceType.SES, style,
                            {model: model.getID(), index: indices}, {model: model.getID()});
                        surfaces.push(surface.surfid);
                        pending.push(surface);
                    }
                }
            }
            const importedCamera = pymolCamera(scene.view, this.CAMERA_Z);
            const depth = importedCamera ? this.CAMERA_Z - importedCamera.view[3]
                : this.CAMERA_Z - this.rotationGroup.position.z;
            const fov = importedCamera?.fov ?? this.fov;
            const viewportHeight = this.HEIGHT / (this.rows || 1);
            // PyMOL converts pixel widths to model units at the view origin.
            // A hidden viewer has no pixel scale; use PyMOL's reference scale.
            const pixelSize = viewportHeight > 0 ? Math.max(1e-6,
                2 * depth * Math.tan(fov * Math.PI / 360) / viewportHeight) : 0.06;
            for (const distance of scene.distances) {
                const {start, end, color, labelColor, digits, dash, label} = distance;
                const length = Math.hypot(end.x - start.x, end.y - start.y, end.z - start.z);
                const radius = pymolDistanceRadius(distance, pixelSize);
                if (dash && length > 0 && radius > 0) {
                    const segments = pymolDistanceSegments(distance);
                    if (segments.length) {
                        const shape = this.addShape({color});
                        shapes.push(shape);
                        const cap = distance.roundEnds ? 2 : 1;
                        for (const segment of segments) {
                            shape.addCylinder({...segment, color, radius, fromCap: cap, toCap: cap});
                        }
                        shape.finalize();
                    }
                }
                if (label) {
                    const position = {x: (start.x + end.x) / 2, y: (start.y + end.y) / 2, z: (start.z + end.z) / 2};
                    labels.push(this.addLabel(length.toFixed(digits), {position, fontColor: labelColor, showBackground: false}, undefined, true));
                }
            }
            await Promise.all(pending);
            if (!this.isDestroyed()) {
                if (scene.transparencyMode !== undefined) this.setTransparencyMode(scene.transparencyMode);
                this.setBackgroundColor(scene.backgroundColor, 1);
                const camera = pymolCamera(scene.view, this.CAMERA_Z);
                if (camera) {
                    this.setCameraParameters({orthographic: camera.orthographic, fov: camera.fov});
                    this.setSlab(camera.near, camera.far);
                    this.setView(camera.view);
                } else if (models.length) this.zoomTo({model: models.map(m => m.getID())});
                this.render();
            }
        } catch (error) {
            if (!this.isDestroyed()) {
                surfaces.forEach(id => this.removeSurface(id));
                this.removeLabels(labels);
                shapes.forEach(shape => this.removeShape(shape));
                models.forEach(model => { if (this.getModel(model.getID()) === model) this.removeModel(model); });
            }
            throw error;
        }
        return {models, labels, shapes, surfaces, unsupported: scene.unsupported};
    }

    /**
     * Parse a multimodel file into separate models in this viewer.
     * For a single model with animation frames, use {@link GLViewer#addModelsAsFrames}.
     * For one combined model, use {@link GLViewer#addAsOneMolecule}.
     *
     * @param {string|ArrayBuffer|Uint8Array|Object} data - File contents or parser-specific input.
     * @param {string} format - Input format (see {@link FileFormats}).
     * @param {ParserOptionsSpec} [options] - Parser options. PSE uses the saved state of each molecular object.
     * @return {Array<GLModel>} The viewer's complete model array, including pre-existing
     * models and any empty slots left by model removal; not only the newly added models.
     * @example <caption>Load both structures as independently styled models.</caption>
     * var pdb = [
     *   "MODEL        1",
     *   "HETATM    1  C1  LIG A   1      -0.600  -1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600  -1.500   0.000  1.00  0.00           O",
     *   "ENDMDL",
     *   "MODEL        2",
     *   "HETATM    1  C1  LIG A   1      -0.600   1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600   1.500   0.000  1.00  0.00           O",
     *   "ENDMDL"
     * ].join("\n");
     * var models = viewer.addModels(pdb, "pdb");
     * models[0].setStyle({}, {stick: {color: "royalblue", radius: 0.3}});
     * models[1].setStyle({}, {stick: {color: "orange", radius: 0.3}});
     * viewer.addLabel("Two models / two atoms each", {
     *   useScreen: true, position: {x: 12, y: 20, z: 0},
     *   fontSize: 14, fontColor: "black", showBackground: false
     * });
     * viewer.zoomTo();
     * viewer.render();
     */
    public addModels(data, format: string, options?) {
        options = this.getModelOpt(options);
        options.multimodel = true;
        options.frames = !isPSEFormat(format); // PSE objects coexist in one state.

        var modelatoms = GLModel.parseMolData(data, format, options);
        this.addParsedModels(modelatoms, options);
        return this.models;
    };

    private addParsedModels(modelatoms, options): GLModel[] {
        const added: GLModel[] = [];
        for (let i = 0; i < modelatoms.length; i++) {
            var newModel = new GLModel(this.models.length, options, this);
            newModel.setAtomDefaults(modelatoms[i]);
            newModel.addFrame(modelatoms[i]);
            newModel.setFrame(0);
            if (modelatoms.modelData)
                newModel.setModelData(modelatoms.modelData[i]);
            newModel.setDontDuplicateAtoms(!options.duplicateAssemblyAtoms);
            this.models.push(newModel);
            added.push(newModel);
        }
        return added;
    }

    /**
     * Create and add model to viewer. Given multimodel file and its format,
     * each structure becomes a frame of the same model, initially displaying
     * frame zero. Use {@link GLViewer#setFrame} for a single frame or
     * {@link GLViewer#animate} for playback.
     *
     * @param {string} data - Input data
     * @param {string} format - Input format (see {@link FileFormats})
     * @return {GLModel}
     *
     * @example
            $3Dmol.get('../test_structs/multiple2.xyz', function(data){
              viewer.addModelsAsFrames(data, "xyz");
              viewer.animate({loop: "forward",reps: 1});
              viewer.setStyle({stick:{colorscheme:'magentaCarbon'}});
              viewer.zoomTo();
              viewer.render();
          });
     * @example <caption>Load the same input as one model with two frames.</caption>
     * var pdb = [
     *   "MODEL        1",
     *   "HETATM    1  C1  LIG A   1      -0.600  -1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600  -1.500   0.000  1.00  0.00           O",
     *   "ENDMDL",
     *   "MODEL        2",
     *   "HETATM    1  C1  LIG A   1      -0.600   1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600   1.500   0.000  1.00  0.00           O",
     *   "ENDMDL"
     * ].join("\n");
     * var model = viewer.addModelsAsFrames(pdb, "pdb");
     * model.setStyle({}, {stick: {radius: 0.25}, sphere: {scale: 0.3}});
     * // Frame zero is displayed initially; the other structure is not drawn yet.
     * viewer.addLabel("One model / two frames / frame 0", {
     *   useScreen: true, position: {x: 12, y: 20, z: 0},
     *   fontSize: 14, fontColor: "black", showBackground: false
     * });
     * viewer.zoomTo();
     * viewer.render();
     */
    public addModelsAsFrames(data, format: string, options?) {
        options = this.getModelOpt(options);
        options.multimodel = true;
        options.frames = true;
        var m = new GLModel(this.models.length, options, this);
        m.addMolData(data, format, options);
        this.models.push(m);

        return m;
    };

    /**
     * Create and add model to viewer. Given multimodel file and its format,
     * all structures are combined into one model, displayed together rather than
     * as animation frames. Use {@link GLViewer#addModels} for separate models.
     *
     * Text CIF (`cif`/`mcif`) combines models within each data block only. Each
     * block remains a separate frame of the returned model, initially displaying
     * the first nonempty block. See {@link CIF} for data-block and ensemble behavior.
     *
     * @param {string} data - Input data
     * @param {string} format - Input format (see {@link FileFormats})
     * @return {GLModel}
     @example


          $3Dmol.get('../test_structs/multiple.sdf', function(data){
              viewer.addAsOneMolecule(data, "sdf");
              viewer.zoomTo();
              viewer.render();
          });
     * @example <caption>Combine the same input into one model displaying all atoms.</caption>
     * var pdb = [
     *   "MODEL        1",
     *   "HETATM    1  C1  LIG A   1      -0.600  -1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600  -1.500   0.000  1.00  0.00           O",
     *   "ENDMDL",
     *   "MODEL        2",
     *   "HETATM    1  C1  LIG A   1      -0.600   1.500   0.000  1.00  0.00           C",
     *   "HETATM    2  O1  LIG A   1       0.600   1.500   0.000  1.00  0.00           O",
     *   "ENDMDL"
     * ].join("\n");
     * var model = viewer.addAsOneMolecule(pdb, "pdb");
     * model.setStyle({}, {stick: {radius: 0.25}, sphere: {scale: 0.3}});
     * viewer.addLabel("One model / four atoms together", {
     *   useScreen: true, position: {x: 12, y: 20, z: 0},
     *   fontSize: 14, fontColor: "black", showBackground: false
     * });
     * viewer.zoomTo();
     * viewer.render();
     */
    public addAsOneMolecule(data, format: string, options?) {
        options = this.getModelOpt(options);
        options.multimodel = true;
        options.onemol = true;
        var m = new GLModel(this.models.length, options, this);
        m.addMolData(data, format, options);
        this.models.push(m);

        return m;
    };


    /**
     * Delete specified model from viewer
     *
     * @param {GLModel|number} model
     */
    public removeModel(model?: GLModel | number) {
        model = this.getModel(model);
        if (!model)
            return;
        model.removegl(this.modelGroup);
        delete this.models[model.getID()];
        // clear off back of model array
        while (this.models.length > 0
            && typeof (this.models[this.models.length - 1]) === "undefined")
            this.models.pop();
        return this;
    };

    /**
     * Delete all existing models
     */
    public removeAllModels() {
        for (var i = 0; i < this.models.length; i++) {
            var model = this.models[i];
            if (model) model.removegl(this.modelGroup);

        }
        this.models.splice(0, this.models.length); //don't simply overwrite array in case linked
        return this;
    };

    /**
     * Export one or all of the loaded models into ChemDoodle compatible JSON.
     * @param {boolean} includeStyles - Whether or not to include style information.
     * @param {number} modelID - Optional parameter for which model to export. If left out, export all of them.
     * @return {string}
     */
    public exportJSON(includeStyles: boolean, modelID: number) {
        var object: any = {};
        if (modelID === undefined) {
            object.m = this.models.map(function (model) {
                return model.toCDObject(includeStyles);
            });
        } else {
            object.m = [this.models[modelID].toCDObject()];
        }
        return JSON.stringify(object);
    };

    /**
     * Export a static binary glTF 2.0 scene in model coordinates (one unit per angstrom).
     * Includes visible models as meshes or lines, rendered shapes and rendered surfaces.
     * Await any surface calculations and call render() before exporting. This synchronous
     * operation does not move the camera or redraw the viewer. Labels, volumes, screen
     * effects, line widths and imposter-only per-atom opacity are not exported.
     * @returns {ArrayBuffer} GLB bytes suitable for a Blob of type model/gltf-binary.
     */
    public exportGLB(): ArrayBuffer {
        const roots: Object3D[] = [];
        for (const model of this.models) {
            if (model && !model.isHidden()) roots.push(model.createExportObject());
        }
        for (const shape of this.shapes) {
            if (shape instanceof GLShape) {
                const object = shape.getRenderedObject();
                if (object) roots.push(object);
            }
        }
        for (const surface of Object.values(this.surfaces)) {
            for (const part of surface) {
                if (part.lastGL) roots.push(part.lastGL);
            }
        }
        return encodeGLB(roots);
    }

    /** return a VRML string representation of the scene.  Include VRML header information
     * @return {string} VRML representation.
     */
    public exportVRML() {
        var savedmodelGroup = this.modelGroup;
        this.applyToModels("removegl", this.modelGroup); //cleanup
        this.modelGroup = new Object3D();
        //rendering with plain mesh
        this.render(null, { supportsImposters: false, supportsAIA: false, regen: true });
        var ret = '#VRML V2.0 utf8\n' + this.modelGroup.vrml() + '\n';
        this.applyToModels("removegl", this.modelGroup); //cleanup
        this.modelGroup = savedmodelGroup;
        return ret;
    };

    /**
     * Create a new model from atoms specified by sel.
     * If extract, removes selected atoms from existing models
     *
     * @param {AtomSelectionSpec} sel - Atom selection specification
     * @param {boolean=} extract - If true, remove selected atoms from existing models
     * @return {GLModel}
     */
    public createModelFrom(sel: AtomSelectionSpec, extract: boolean = false) {
        var m = new GLModel(this.models.length, this.defaultcolors, this);
        for (var i = 0; i < this.models.length; i++) {
            if (this.models[i]) {
                var atoms = this.models[i].selectedAtoms(sel);
                m.addAtoms(atoms);
                if (extract)
                    this.models[i].removeAtoms(atoms);
            }
        }
        this.models.push(m);
        return m;
    };

    private applyToModels(func: string, sel: any, value1?, value2?, value3?, value4?, value5?) {

        //apply func to all models that are selected by sel with value1 and 2
        //sel might not be a selection, in which case getModelList returns everything
        var ms = this.getModelList(sel);
        for (var i = 0; i < ms.length; i++) {
            ms[i][func](sel, value1, value2, value3, value4, value5);
        }
    }

    /**
     * Replace all style properties on selected atoms. Styles on unselected
     * atoms are unchanged. Pass an empty style object to hide the selection,
     * or use {@link GLViewer#addStyle} to preserve existing representations.
     * With one argument, that argument is a style applied to all atoms.
     * Call render() to display the change.
     *
     * @param {AtomSelectionSpec} sel - Atom selection specification.  Can be omitted to select all.
     * @param {AtomStyleSpec} style - Style spec to apply to specified atoms
     *
     * @example
     viewer.setBackgroundColor(0xffffffff);
    $3Dmol.download('pdb:5IRE',viewer,{doAssembly: false},function(m) {
    m.setStyle({chain:'A'},{'cartoon':{color:'spectrum'}});
    m.setStyle({chain:'C'},{'cartoon':{style:'trace',color:'blue'}});
    m.setStyle({chain:'E'},{'cartoon':{tubes:true,arrows:true,color:'green',opacity:0.75}});
    m.setStyle({chain:'B'},{'cartoon':{color:'red',opacity:0.5}});
    m.setStyle({chain:'D'},{'cartoon':{style:'trace',color:'grey',opacity:0.75}});
    m.setStyle({chain:'F'},{'cartoon':{arrows:true,color:'white'}});
    // viewer.addStyle({chain:'B'},{line:{}});
    viewer.zoomTo();
    viewer.render();
    });
     */
    public setStyle(sel: AtomSelectionSpec, style: AtomStyleSpec);
    public setStyle(sel: AtomStyleSpec);
    public setStyle(sel: unknown, style?: unknown) {
        if (typeof (style) === 'undefined') {
            //if a single argument is provided, assume it is a style and select all
            style = sel as AtomStyleSpec;
            sel = {};
        }

        this.applyToModels("setStyle", sel, style, false);
        return this;
    };

    /**
     * Merge style properties into selected atoms' existing styles.
     * Existing representations are retained; properties supplied for the same
     * representation overwrite matching properties. With one argument, that
     * argument is a style applied to all atoms. Call render() to display the change.
     *
     * @param {AtomSelectionSpec} sel - Atom selection specification.  Can be omitted to select all
     * @param {AtomStyleSpec} style - style spec to add to specified atoms
     @example

    $3Dmol.download('pdb:5IRE',viewer,{doAssembly: false},function(m) {
    viewer.setStyle({cartoon:{}});
    //keep cartoon style, but show thick sticks for chain A
    viewer.addStyle({chain:'A'},{stick:{radius:.5,colorscheme:"magentaCarbon"}});
    viewer.zoomTo();
    viewer.render();
    });
     * @example <caption>Replacement on the left; additive styling on the right.</caption>
     * function addPair(x) {
     *   var model = viewer.addModel();
     *   model.addAtoms([
     *     {elem: "C", x: x, y: -0.8, z: 0, bonds: [1], bondOrder: [1]},
     *     {elem: "O", x: x, y: 0.8, z: 0, bonds: [0], bondOrder: [1]}
     *   ]);
     *   return model;
     * }
     * var left = addPair(-2);
     * var right = addPair(2);
     * viewer.setStyle({}, {sphere: {radius: 0.55}});
     * // setStyle removes the left model's spheres; addStyle retains the right ones.
     * viewer.setStyle({model: left}, {stick: {radius: 0.2, color: "orange"}});
     * viewer.addStyle({model: right}, {stick: {radius: 0.2, color: "orange"}});
     * viewer.addLabel("setStyle", {
     *   position: {x: -2, y: 1.8, z: 0}, alignment: "center",
     *   fontColor: "black", showBackground: false
     * });
     * viewer.addLabel("addStyle", {
     *   position: {x: 2, y: 1.8, z: 0}, alignment: "center",
     *   fontColor: "black", showBackground: false
     * });
     * viewer.zoomTo();
     * viewer.render();
     */
    public addStyle(sel: AtomSelectionSpec, style: AtomStyleSpec);
    public addStyle(sel: AtomStyleSpec);
    public addStyle(sel: unknown, style?: unknown) {
        if (typeof (style) === 'undefined') {
            //if a single argument is provided, assume it is a style and select all
            style = sel;
            sel = {};
        }
        this.applyToModels("setStyle", sel, style, true);
        return this;
    };


    /**
     * Set click-handling properties to all selected atoms. *Important*: render must be called for this to take effect.
     *
     * @param {AtomSelectionSpec} sel - atom selection to apply clickable settings to
     * @param {boolean} clickable - whether click-handling is enabled for the selection
     * @param {function} callback - function called when an atom in the selection is clicked. The function is passed
     * the selected (foremost) object, the viewer, the triggering event, the associated container, and a list
     * of all intersecting objects with their distances from the viewer.
     *
     * @example
        $3Dmol.download("cid:307900",viewer,{},function(){

               viewer.setStyle({},{sphere:{}});
               viewer.setClickable({},true,function(atom,viewer,event,container) {
                   viewer.addLabel(atom.resn+":"+atom.atom,{position: atom, backgroundColor: 'darkgreen', backgroundOpacity: 0.8});
               });
               viewer.render();
    });
     */
    public setClickable(sel: AtomSelectionSpec, clickable: boolean, callback) {
        this.applyToModels("setClickable", sel, clickable, callback);
        return this;
    };
    /** Set hover handling for selected atoms. Call render() to update hit testing.
     *
     * @param {AtomSelectionSpec} sel - atom selection to apply hoverable settings to
     * @param {boolean} hoverable - whether hover-handling is enabled for the selection
     * @param {function} hover_callback - function called when an atom in the selection is hovered over.  The function has the same signature as a click handler.
     * @param {function} unhover_callback - function called when the mouse moves out of the hover area
    @example
    $3Dmol.download("pdb:1ubq",viewer,{},function(){

           viewer.setHoverable({},true,function(atom,viewer,event,container) {
               if(!atom.label) {
                atom.label = viewer.addLabel(atom.resn+":"+atom.atom,{position: atom, backgroundColor: 'mintcream', fontColor:'black'});
               }
           },
           function(atom,viewer) {
               if(atom.label) {
                viewer.removeLabel(atom.label);
                delete atom.label;
               }
            }
           );
           viewer.setStyle({},{stick:{}});
           viewer.render();
    });

     */
    public setHoverable(sel: AtomSelectionSpec, hoverable: boolean, hover_callback, unhover_callback) {
        this.applyToModels("setHoverable", sel, hoverable, hover_callback, unhover_callback);
        return this;
    };

    /** enable context menu and callback of selected atoms
     *
     * @param {AtomSelectionSpec} sel - atom selection to apply hoverable settings to
     * @param {boolean} contextMenuEnabled - whether contextMenu-handling is enabled for the selection

     */
    public enableContextMenu(sel: AtomSelectionSpec, contextMenuEnabled: boolean) {
        this.applyToModels("enableContextMenu", sel, contextMenuEnabled);
        return this;
    };

    /**
     * If  atoms have dx, dy, dz properties (in some xyz files), vibrate populates each model's frame property based on parameters.
     * Models can then be animated
     *
     * @param {number} numFrames - number of frames to be created, default to 10
     * @param {number} amplitude - amplitude of distortion, default to 1 (full)
     * @param {boolean} bothways - if true, extend both in positive and negative directions by numFrames
     * @param {ArrowSpec} arrowSpec - specification for drawing animated arrows. If color isn't specified, atom color (sphere, stick, line preference) is used.
     */
    public vibrate(numFrames: number, amplitude: number, bothways: boolean, arrowSpec: ArrowSpec) {
        this.applyToModels("vibrate", numFrames, amplitude, bothways, arrowSpec);
        return this;
    };

    /**
     * @param {AtomSelectionSpec} sel
     * @param {string} prop
     * @param {Gradient|string} scheme
     * @param {object} range
     */
    public setColorByProperty(sel: AtomSelectionSpec, prop: string, scheme: Gradient | string, range) {
        this.applyToModels("setColorByProperty", sel, prop, scheme, range);
        return this;
    };

    /**
     * @param {AtomSelectionSpec} sel
     * @param {object} colors
     */
    public setColorByElement(sel: AtomSelectionSpec, colors) {
        this.applyToModels("setColorByElement", sel, colors);
        return this;
    };

    /**
     *
     * @param {AtomSpec[]} atomlist
     * @param {Array}
     *            extent
     * @return {Array}
     */
    private static getAtomsWithin(atomlist: AtomSpec[], extent) {
        var ret = [];

        for (let i = 0; i < atomlist.length; i++) {
            var atom = atomlist[i];
            if (typeof (atom) == "undefined")
                continue;

            if (atom.x < extent[0][0] || atom.x > extent[1][0])
                continue;
            if (atom.y < extent[0][1] || atom.y > extent[1][1])
                continue;
            if (atom.z < extent[0][2] || atom.z > extent[1][2])
                continue;
            ret.push(atom);
        }
        return ret;
    };

    // return volume of extent
    private static volume(extent) {
        var w = extent[1][0] - extent[0][0];
        var h = extent[1][1] - extent[0][1];
        var d = extent[1][2] - extent[0][2];
        return w * h * d;
    }; // volume
    /*
     * Break up bounding box/atoms into smaller pieces so we can parallelize
     * with webworkers and also limit the size of the working memory Returns
     * a list of bounding boxes with the corresponding atoms. These extents
     * are expanded by 4 angstroms on each side.
     */
    /**
     *
     * @param {Array}
     *            extent
     * @param {AtomSpec[]} atomlist
     * @param {AtomSpec[]} atomstoshow
     * @return {Array}
     */
    private carveUpExtent(extent, atomlist: AtomSpec[], atomstoshow: AtomSpec[]) {
        let ret = [];

        // Atom indices are local to each model. Surface selections may combine
        // models, and their independently copied atoms cannot be keyed by identity.
        const atomKey = (atom: AtomSpec) => `${atom.model}:${atom.index}`;
        const index2atomlist = new Map<string, number>();
        for (let i = 0, n = atomlist.length; i < n; i++) {
            index2atomlist.set(atomKey(atomlist[i]), i);
        }

        let atomsToListIndex = function (atoms: AtomSpec[]) {
            //return a list of indices into atomlist
            let ret = [];
            for (let i = 0, n = atoms.length; i < n; i++) {
                const index = index2atomlist.get(atomKey(atoms[i]));
                if (index !== undefined) ret.push(index);
            }
            return ret;
        };
        let copyExtent = function (extent) {
            // copy just the dimensions
            let ret = [];
            ret[0] = [extent[0][0], extent[0][1], extent[0][2]];
            ret[1] = [extent[1][0], extent[1][1], extent[1][2]];
            return ret;
        }; // copyExtent
        let splitExtentR = function (extent) {
            // recursively split until volume is below maxVol
            if (GLViewer.volume(extent) < GLViewer.maxVolume) {
                return [extent];
            } else {
                // find longest edge
                var w = extent[1][0] - extent[0][0];
                var h = extent[1][1] - extent[0][1];
                var d = extent[1][2] - extent[0][2];

                var index;

                if (w > h && w > d) {
                    index = 0;
                } else if (h > w && h > d) {
                    index = 1;
                } else {
                    index = 2;
                }

                // create two halves, splitting at index
                var a = copyExtent(extent);
                var b = copyExtent(extent);
                var mid = (extent[1][index] - extent[0][index]) / 2
                    + extent[0][index];
                a[1][index] = mid;
                b[0][index] = mid;

                var alist = splitExtentR(a);
                var blist = splitExtentR(b);
                return alist.concat(blist);
            }
        }; // splitExtentR

        // divide up extent
        let splits = splitExtentR(extent);
        // now compute atoms within expanded (this could be more efficient)
        let off = 6; // enough for water and 2*r, also depends on scale
        // factor
        for (let i = 0, n = splits.length; i < n; i++) {
            let e = copyExtent(splits[i]);
            e[0][0] -= off;
            e[0][1] -= off;
            e[0][2] -= off;
            e[1][0] += off;
            e[1][1] += off;
            e[1][2] += off;

            let atoms = GLViewer.getAtomsWithin(atomlist, e);
            let toshow = GLViewer.getAtomsWithin(atomstoshow, splits[i]);

            // ultimately, divide up by atom for best meshing
            ret.push({
                extent: splits[i],
                atoms: atomsToListIndex(atoms),
                toshow: atomsToListIndex(toshow)
            });
        }

        return ret;
    };

    // create a mesh defined from the passed vertices and faces and material
    // Just create a single geometry chunk - broken up whether sync or not
    /**
     *
     * @param {AtomSpec[]} atoms
     * @param {{vertices:number,faces:number}}
     *            VandF
     * @param {MeshLambertMaterial}
     *            mat
     * @return {Mesh}
     */
    private static generateSurfaceMesh(atoms: AtomSpec[], VandF, mat: MeshLambertMaterial, style?: SurfaceStyleSpec) {
        var geo = new Geometry(true);
        // Only one group per call to generate surface mesh (addSurface
        // should split up mesh render)
        var geoGroup = geo.updateGeoGroup(0);

        // set colors for vertices
        var colors = [];
        if (style === undefined) {
            for (let i = 0, il = atoms.length; i < il; i++) {
                var atom = atoms[i];
                if (atom) {
                    if (typeof (atom.surfaceColor) != "undefined") {
                        colors[i] = atom.surfaceColor;
                    } else if (atom.color) // map from atom
                        colors[i] = CC.color(atom.color);
                }
            }
        }

        var vertexArray = geoGroup.vertexArray;
        // reconstruct vertices and faces
        var v = VandF.vertices;
        for (let i = 0, il = v.length; i < il; i++) {
            let offset = geoGroup.vertices * 3;
            vertexArray[offset] = v[i].x;
            vertexArray[offset + 1] = v[i].y;
            vertexArray[offset + 2] = v[i].z;
            geoGroup.vertices++;
        }

        //set colorArray of there are per-atom colors
        var colorArray = geoGroup.colorArray;
        let atomArray = geoGroup.atomArray;

        if (style !== undefined) {
            // Resolve restyled colors after trimming the geometry arrays below.
            for (let i = 0, il = v.length; i < il; i++) {
                atomArray[i] = atoms[v[i].atomid];
            }
        }
        else if (mat.voldata && mat.volscheme) {
            //convert volumetric data into colors
            var scheme = mat.volscheme;
            var voldata = mat.voldata;
            var range = scheme.range() || [-1, 1];
            for (let i = 0, il = v.length; i < il; i++) {
                let A = v[i].atomid;
                let val = voldata.getVal(v[i].x, v[i].y, v[i].z);
                let col = CC.color(scheme.valueToHex(val, range));
                let offset = i * 3;
                colorArray[offset] = col.r;
                colorArray[offset + 1] = col.g;
                colorArray[offset + 2] = col.b;
                atomArray[i] = atoms[A];
            }
        }
        else if (colors.length > 0) { //have atom colors
            for (let i = 0, il = v.length; i < il; i++) {
                let A = v[i].atomid;
                let offsetA = i * 3;

                colorArray[offsetA] = colors[A].r;
                colorArray[offsetA + 1] = colors[A].g;
                colorArray[offsetA + 2] = colors[A].b;
                atomArray[i] = atoms[A];
            }
        }

        var faces = VandF.faces;
        geoGroup.faceidx = faces.length;
        geo.initTypedArrays();
        if (style !== undefined) {
            GLViewer.colorSurfaceGeometry(geo, style, mat);
        }

        var verts = geoGroup.vertexArray;
        var normalArray = geoGroup.normalArray;
        var vA = new Vector3(), vB = new Vector3(), vC = new Vector3(), norm;

        // Setup colors, faces, and normals
        for (let i = 0, il = faces.length; i < il; i += 3) {

            var a = faces[i], b = faces[i + 1], c = faces[i + 2];
            var offsetA = a * 3, offsetB = b * 3, offsetC = c * 3;

            // setup Normals
            // todo - calculate normals in parallel code
            vA.set(verts[offsetA] || 0, verts[offsetA + 1] || 0,
                verts[offsetA + 2] || 0);
            vB.set(verts[offsetB] || 0, verts[offsetB + 1] || 0,
                verts[offsetB + 2] || 0);
            vC.set(verts[offsetC] || 0, verts[offsetC + 1] || 0,
                verts[offsetC + 2] || 0);

            vC.subVectors(vC, vB);
            vA.subVectors(vA, vB);
            vC.cross(vA);

            // face normal
            norm = vC;
            norm.normalize();

            normalArray[offsetA] += norm.x;
            normalArray[offsetB] += norm.x;
            normalArray[offsetC] += norm.x;
            normalArray[offsetA + 1] += norm.y;
            normalArray[offsetB + 1] += norm.y;
            normalArray[offsetC + 1] += norm.y;
            normalArray[offsetA + 2] += norm.z;
            normalArray[offsetB + 2] += norm.z;
            normalArray[offsetC + 2] += norm.z;

        }
        geoGroup.faceArray = new Uint16Array(faces);
        var mesh = new Mesh(geo, mat as Material);
        return mesh;
    };

    // do same thing as worker in main thread
    /**
     *
     * @param {SurfaceType}
     *            type
     * @param {Array}
     *            expandedExtent
     * @param {AtomSpec[]}
     *            extendedAtoms
     * @param {AtomSpec[]}
     *            atomsToShow
     * @param {AtomSpec[]} atoms
     * @param {number}
     *            vol
     * @return {Object}
     */
    private static generateMeshSyncHelper(type: SurfaceType, expandedExtent,
        extendedAtoms: AtomSpec[], atomsToShow: AtomSpec[], atoms: AtomSpec[], vol: number) {
        var ps = new ProteinSurface();
        ps.initparm(expandedExtent, (type === 1) ? false : true, vol);

        ps.fillvoxels(atoms, extendedAtoms);

        ps.buildboundary();

        if (type == SurfaceType.SES || type == SurfaceType.MS) {
            ps.fastdistancemap();
            ps.boundingatom(false);
            ps.fillvoxelswaals(atoms, extendedAtoms);
        }

        ps.marchingcube(type);

        return ps.getFacesAndVertices(atomsToShow);
    };

    /*
     *
     * @param {SurfaceStyleSpec}
     *            style
     * @return {MeshLambertMaterial}
     */
    private static getMatWithStyle(style: SurfaceStyleSpec) {
        let mat = null;
        if (style.onesided) {
            mat = new MeshLambertMaterial();
        } else {
            mat = new MeshDoubleLambertMaterial();
        }
        mat.vertexColors = Coloring.VertexColors;

        for (var prop in style) {
            if (prop === "color" || prop === "map") {
                // ignore
            } else if (style.hasOwnProperty(prop))
                mat[prop] = style[prop];
        }
        if (style.opacity !== undefined) {
            if (style.opacity === 1)
                mat.transparent = false;
            else
                mat.transparent = true;
        }

        if (style.wireframe !== undefined) {
            mat.wireframe = style.wireframe;
        }

        return mat;
    }

    /**
     * Adds an explicit mesh as a surface object.
     * @param {Mesh}
     *            mesh
     * @returns {number} surfid
     */
    public addMesh(mesh: Mesh) {
        let surfobj: SurfObj = {
            geo: mesh.geometry,
            mat: mesh.material,
            done: true,
            finished: false, //the renderer finishes surfaces when they are done
            symmetries: []
        };
        var surfid = this.nextSurfID();
        this.surfaces[surfid] = new Surface([surfobj]);
        this.surfaces[surfid].style = { wireframe: mesh.material.wireframe };
        // A dispose listener may reattach another material from the retiring batch.
        this.retiringSurfaceMaterials?.delete(mesh.material);
        return surfid;
    };

    //return a shallow copy of list l, e.g., for atoms so we can
    //ignore superficial changes (ie surfacecolor, position) that happen
    //while we're surface building
    private static shallowCopy(l) {
        var ret = [];
        let length = l.length;
        for (let i = 0; i < length; i++) {
            ret[i] = extend({}, l[i]);
        }
        return ret;
    };



    /**
     * Add surface representation to atoms
     * @param {SurfaceType|string} stype - Surface type (VDW, MS, SAS, or SES); string names are case-insensitive.
     * @param {SurfaceStyleSpec} [style={}] - Surface material and coloring.
     * @param {AtomSelectionSpec} [atomsel={}] - Atoms whose surface is displayed; defaults to all atoms.
     * @param {AtomSelectionSpec} [allsel] - Atoms used to calculate the surface;
     * defaults to atomsel. A larger selection includes neighboring atoms' occlusion.
     * @param {AtomSelectionSpec} [focus] - Prioritize chunks near these atoms; does not change the final surface.
     * @param {function} [surfacecallback] - Completion callback. Receives the surface ID normally.
     * With symmetry preprocessing, receives an array repeating that ID once per contributing model
     * (an empty array if no models contribute).
     * @return {Promise|number} Without a callback, returns a Promise resolving to the numeric surface ID;
     * its surfid property exposes that ID immediately. With a callback, returns the numeric ID immediately.
     * Removing the surface stops pending generation and still resolves its original ID (and invokes
     * the callback); the ID does not imply that the surface still exists. Destroying the viewer
     * also settles the Promise but suppresses the completion callback.
     * Use the Promise form to handle computation failures, which reject the Promise.
     * @example <caption>Use neighboring atoms for occlusion while displaying only the selected surface.</caption>
     * function addPair(x) {
     *   var model = viewer.addModel();
     *   model.addAtoms([
     *     {elem: "C", x: x, y: 0, z: 0},
     *     {elem: "C", x: x + 1.8, y: 0, z: 0}
     *   ]);
     *   return model;
     * }
     * var left = addPair(-4);
     * var right = addPair(3);
     * viewer.setStyle({}, {sphere: {radius: 0.3, color: "black"}});
     * viewer.addLabel("Isolated atom", {
     *   position: {x: -4, y: 2.3, z: 0}, alignment: "center",
     *   fontColor: "black", showBackground: false
     * });
     * viewer.addLabel("Neighbor occlusion", {
     *   position: {x: 3, y: 2.3, z: 0}, alignment: "center",
     *   fontColor: "black", showBackground: false
     * });
     * (async function () {
     *   await Promise.all([
     *     viewer.addSurface("VDW", {opacity: 0.8, color: "royalblue"},
     *       {model: left, index: 0}, {model: left, index: 0}),
     *     viewer.addSurface("VDW", {opacity: 0.8, color: "orange"},
     *       {model: right, index: 0}, {model: right})
     *   ]);
     *   // Both surfaces are complete before drawing and exporting the image.
     *   viewer.zoomTo();
     *   viewer.zoom(0.65); // Include the surfaces beyond the atom centers.
     *   viewer.render();
     *   var imageURI = viewer.pngURI(); // Use this data URI as an img element's src.
     * })();
     */
    public addSurface(stype: SurfaceType | string, style: SurfaceStyleSpec = {}, atomsel: AtomSelectionSpec = {},
        allsel?: AtomSelectionSpec, focus?: AtomSelectionSpec, surfacecallback?) {
        // type 1: VDW 2: MS 3: SAS 4: SES
        // if sync is true, does all work in main thread, otherwise uses
        // workers
        // with workers, must ensure group is the actual modelgroup since
        // surface
        // will get added asynchronously
        // all atoms in atomlist are used to compute surfaces, but only the
        // surfaces
        // of atomsToShow are displayed (e.g., for showing cavities)
        // if focusSele is specified, will start rending surface around the

        //surfacecallback gets called when done
        let surfid = this.nextSurfID();
        let mat = null;
        let self = this;
        let type: SurfaceType | 0 = SurfaceType.VDW;

        if (typeof stype == "string") {
            if (GLViewer.surfaceTypeMap[stype.toUpperCase()] !== undefined)
                type = GLViewer.surfaceTypeMap[stype.toUpperCase()];
            else {
                console.log("Surface type : " + stype + " is not recognized");
            }
        } else if (typeof stype == "number") {
            type = stype;
        }

        // atoms specified by this selection
        var atomlist = null, focusSele = null;
        //TODO: currently generating a shallow copy to avoid problems when atoms are chagned
        //during surface generation - come up with a better solution
        var atomsToShow = GLViewer.shallowCopy(this.getAtomsFromSel(atomsel));
        if (!allsel) {
            atomlist = atomsToShow;
        }
        else {
            atomlist = GLViewer.shallowCopy(this.getAtomsFromSel(allsel));
        }

        adjustVolumeStyle(style);
        var symmetries = false;
        var n;
        for (n = 0; n < this.models.length; n++) {
            if (this.models[n]) {
                var symMatrices = this.models[n].getSymmetries();
                if (symMatrices.length > 1 || (symMatrices.length == 1 && !(symMatrices[0].isIdentity()))) {
                    symmetries = true;
                    break;
                }
            }
        }

        var addSurfaceHelper = function addSurfaceHelper(surfobj: SurfObj, atomlist: AtomSpec[], atomsToShow: AtomSpec[]) {
            const job = self.createSurfaceJob(surf, surfid);
            if (!job.active()) return job.promise;
            try {
                if (!focus) {
                    focusSele = atomsToShow;
                } else {
                    focusSele = GLViewer.shallowCopy(self.getAtomsFromSel(focus));
                }

                var atom;
                var extent = getExtent(atomsToShow, true);
                if (style.map && style.map.prop) {
                    // map color space using already set atom properties
                    var prop = style.map.prop;
                    let scheme = getGradient(style.map.scheme || style.map.gradient || new Gradient.RWB());
                    let range = scheme.range();
                    if (!range) {
                        range = getPropertyRange(atomsToShow, prop);
                    }
                    style.colorscheme = { prop: prop as string, gradient: scheme };

                }

                //cache surface color on each atom
                for (let i = 0, il = atomlist.length; i < il; i++) {
                    if (!job.active()) return job.promise;
                    atom = atomlist[i];
                    atom.surfaceColor = getColorFromStyle(atom, style);
                }

                if (!job.active()) return job.promise;

                var totalVol = GLViewer.volume(extent); // used to scale resolution
                var extents = self.carveUpExtent(extent, atomlist, atomsToShow);

                if (focusSele && focusSele.length && focusSele.length > 0) {
                    var seleExtent = getExtent(focusSele, true);
                    // sort by how close to center of seleExtent
                    var sortFunc = function (a, b) {
                        var distSq = function (ex, sele) {
                            // distance from e (which has no center of mass) and
                            // sele which does
                            var e = ex.extent;
                            var x = e[1][0] - e[0][0];
                            var y = e[1][1] - e[0][1];
                            var z = e[1][2] - e[0][2];
                            var dx = (x - sele[2][0]);
                            dx *= dx;
                            var dy = (y - sele[2][1]);
                            dy *= dy;
                            var dz = (z - sele[2][2]);
                            dz *= dz;

                            return dx + dy + dz;
                        };
                        var d1 = distSq(a, seleExtent);
                        var d2 = distSq(b, seleExtent);
                        return d1 - d2;
                    };
                    extents.sort(sortFunc);
                }

                var reducedAtoms = [];
                // to reduce amount data transfered, just pass x,y,z,serial and elem
                for (let i = 0, il = atomlist.length; i < il; i++) {
                    atom = atomlist[i];
                    reducedAtoms[i] = {
                        x: atom.x,
                        y: atom.y,
                        z: atom.z,
                        serial: i,
                        elem: atom.elem
                    };
                }

                var sync = !!(syncSurface);
                if (typeof $3Dmol == "undefined" || typeof $3Dmol.SurfaceWorker == "undefined") {
                    console.log(
                        "$3Dmol.SurfaceWorker is not defined, using synchronous surface generation.",
                    );
                    sync = true;
                }


                const mergeChunk = function (VandF) {
                    if (!job.active()) return false;
                    // Complicated surfaces sometimes have more than 2^16 vertices.
                    const chunks = splitMesh({ vertexArr: VandF.vertices, faceArr: VandF.faces });
                    for (const chunk of chunks) {
                        if (!job.active()) return false;
                        const mesh = GLViewer.generateSurfaceMesh(atomlist, {
                            vertices: chunk.vertexArr, faces: chunk.faceArr
                        }, surfobj.mat as MeshLambertMaterial,
                        surfobj.mat === mat ? undefined : surf.style);
                        // Coloring callbacks may remove the surface while constructing a chunk.
                        if (!job.active()) {
                            mesh.geometry.dispose();
                            return false;
                        }
                        mergeGeos(surfobj.geo, mesh);
                    }
                    return true;
                };

                if (sync) { // Preserve synchronous generation, checking reentrant callbacks between chunks.
                    for (let i = 0; i < extents.length && job.active(); i++) {
                        const VandF = GLViewer.generateMeshSyncHelper(type as SurfaceType, extents[i].extent,
                            extents[i].atoms, extents[i].toshow, reducedAtoms, totalVol);
                        if (!mergeChunk(VandF)) break;
                        self.render();
                    }
                    Promise.resolve().then(function () {
                        if (job.active()) {
                            surfobj.done = true;
                            self.render();
                        }
                        job.finish();
                    }).catch(job.fail);
                } else { // use workers
                    if (!job.active()) return job.promise;
                    if (extents.length === 0) {
                        surfobj.done = true;
                        job.finish();
                        return job.promise;
                    }
                    if (type < 0) type = 0; // negative reserved for atom data
                    const workers: Worker[] = [];
                    let count = 0;
                    const onmessage = function (event) {
                        if (!job.active()) return;
                        try {
                            if (!mergeChunk(event.data)) return;
                            self.render();
                            if (!job.active()) return;
                            if (++count === extents.length) {
                                surfobj.done = true;
                                job.finish();
                            }
                        } catch (error) {
                            job.fail(error);
                        }
                    };
                    const onerror = function (event) {
                        if (!job.active()) return;
                        console.log(event.message + " (" + event.filename + ":" + event.lineno + ")");
                        job.fail(event);
                    };
                    for (let i = 0; i < GLViewer.numWorkers; i++) {
                        const worker = new Worker($3Dmol.SurfaceWorker);
                        workers.push(worker);
                        job.workers.add(worker);
                        worker.onmessage = onmessage;
                        worker.onerror = onerror;
                        worker.postMessage({ type: -1, atoms: reducedAtoms, volume: totalVol });
                    }
                    for (let i = 0; i < extents.length && job.active(); i++) {
                        workers[i % workers.length].postMessage({
                            type: type,
                            expandedExtent: extents[i].extent,
                            extendedAtoms: extents[i].atoms,
                            atomsToShow: extents[i].toshow
                        });
                    }
                }
            } catch (error) {
                job.fail(error);
            }
            return job.promise;
        };

        style = style || {};
        mat = GLViewer.getMatWithStyle(style);
        let surf: Surface = new Surface([]);
        //save configuration of surface
        surf.style = style;
        surf.atomsel = atomsel;
        surf.allsel = allsel;
        surf.focus = focus;
        // Register before generation: coloring and render callbacks can remove this surface.
        this.surfaces[surfid] = surf;
        var promise = null;
        if (symmetries) { //do preprocessing
            var modelsAtomList = {};
            var modelsAtomsToShow = {};
            for (n = 0; n < this.models.length; n++) {
                modelsAtomList[n] = [];
                modelsAtomsToShow[n] = [];
            }
            for (n = 0; n < atomlist.length; n++) {
                modelsAtomList[atomlist[n].model].push(atomlist[n]);
            }
            for (n = 0; n < atomsToShow.length; n++) {
                modelsAtomsToShow[atomsToShow[n].model].push(atomsToShow[n]);
            }
            var promises = [];
            for (n = 0; n < this.models.length; n++) {
                if (modelsAtomsToShow[n].length > 0) {
                    surf.push({
                        geo: new Geometry(true),
                        mat: mat,
                        done: false,
                        finished: false,
                        symmetries: this.models[n].getSymmetries()
                        // also webgl initialized
                    });
                    promises.push(addSurfaceHelper(surf[surf.length - 1], modelsAtomList[n], modelsAtomsToShow[n]));
                }
            }
            promise = Promise.all(promises);
        }
        else {
            surf.push({
                geo: new Geometry(true),
                mat: mat,
                done: false,
                finished: false,
                symmetries: [new Matrix4()]
            });
            promise = addSurfaceHelper(surf[surf.length - 1], atomlist, atomsToShow);
        }
        if (surfacecallback && typeof (surfacecallback) == "function") {
            promise.then(function (surfid) {
                if (!self.isDestroyed()) surfacecallback(surfid);
            });
            return surfid;
        }
        else {
            if (symmetries) promise = promise.then(() => surfid);
            promise.surfid = surfid;
            return promise;
        }
    };

    // Keep jobs attached to the Surface object: numeric IDs can be reused after removal.
    private createSurfaceJob(surface: Surface, surfid: number) {
        const jobs = this.surfaceJobs ?? (this.surfaceJobs = new Map());
        let pending = jobs.get(surface);
        if (!pending) jobs.set(surface, pending = new Set());
        const workers = new Set<Worker>();
        let settled = false;
        let resolve: (id: number) => void;
        let reject: (error: unknown) => void;
        const promise = new Promise<number>((res, rej) => { resolve = res; reject = rej; });
        const release = () => {
            pending.delete(finish);
            if (pending.size === 0) jobs.delete(surface);
            for (const worker of workers) {
                worker.onmessage = null;
                worker.onerror = null;
                worker.terminate();
            }
            workers.clear();
        };
        const finish = () => {
            if (settled) return;
            settled = true;
            release();
            resolve(surfid);
        };
        const fail = (error: unknown) => {
            if (settled) return;
            settled = true;
            release();
            reject(error);
        };
        const active = () => {
            if (settled) return false;
            if (this.surfaces[surfid] !== surface || this.isDestroyed()) {
                finish();
                return false;
            }
            return true;
        };
        pending.add(finish);
        return { promise, workers, active, finish, fail };
    }

    private cancelSurfaceJobs(surface: Surface) {
        const pending = this.surfaceJobs?.get(surface);
        if (pending) for (const cancel of pending) cancel();
    }

    // Keep completed geometry and chunks arriving after a restyle on the same color path.
    private static colorSurfaceGeometry(geometry: Geometry, style: SurfaceStyleSpec, mat: MeshLambertMaterial) {
        if (style.color) {
            mat.color = CC.color(style.color);
            geometry.colorsNeedUpdate = true;
            const c = CC.color(style.color);
            geometry.setColor(c);
        }
        else if (mat.voldata && mat.volscheme) {
            //convert volumetric data into colors
            const scheme = mat.volscheme;
            const voldata = mat.voldata;
            const cc = CC;
            const range = scheme.range() || [-1, 1];
            geometry.setColors(function (x, y, z) {
                let val = voldata.getVal(x, y, z);
                let col = cc.color(scheme.valueToHex(val, range));
                return col;
            });
        } else {
            geometry.colorsNeedUpdate = true;
            for (let geo of geometry.geometryGroups) {
                for (let j = 0; j < geo.vertices; j++) {
                    let c = getColorFromStyle(geo.atomArray[j], style);
                    let off = 3 * j;
                    geo.colorArray[off] = c.r;
                    geo.colorArray[off + 1] = c.g;
                    geo.colorArray[off + 2] = c.b;
                }
            }
        }
    }

    /**
     * Set the surface material to something else, must render change
     * @param {number} surf - Surface ID to apply changes to
     * @param {SurfaceStyleSpec} style - new material style specification
     @example
     $3Dmol.get("data/9002806.cif",function(data){
        viewer.addModel(data);
        viewer.setStyle({stick:{}});
        let surf = viewer.addSurface("SAS");
        surf.then(function() {
            viewer.setSurfaceMaterialStyle(surf.surfid, {color:'blue',opacity:0.5});
            viewer.render();
            });
       });
     */
    public setSurfaceMaterialStyle(surf: number, style: SurfaceStyleSpec) {
        adjustVolumeStyle(style);
        if (this.surfaces[surf]) {
            var surfArr = this.surfaces[surf];
            surfArr.style = style;
            const retiredMaterials = new Set<Material>();
            for (let i = 0; i < surfArr.length; i++) {
                retiredMaterials.add(surfArr[i].mat);
                var mat = surfArr[i].mat = GLViewer.getMatWithStyle(style);
                surfArr[i].mat.side = FrontSide;
                if (style.wireframe) {
                    surfArr[i].geo.setUpWireframe();
                }
                GLViewer.colorSurfaceGeometry(surfArr[i].geo, style, mat);
                surfArr[i].finished = false; // trigger redraw
            }
            this.disposeUnusedSurfaceMaterials(retiredMaterials);
        }
        return this;
    };

    // Recheck ownership at retirement so other surfaces and same-turn reattachments
    // keep their materials. Deferral also lets replacement draws reuse shader programs.
    private disposeUnusedSurfaceMaterials(materials: Iterable<Material>) {
        const schedule = this.pendingSurfaceMaterials.size === 0;
        for (const material of materials) this.pendingSurfaceMaterials.add(material);
        if (!schedule || this.pendingSurfaceMaterials.size === 0) return;
        Promise.resolve().then(() => {
            const pending = this.pendingSurfaceMaterials;
            this.pendingSurfaceMaterials = new Set<Material>();
            this.retiringSurfaceMaterials = pending;
            try {
                for (const id in this.surfaces) {
                    if (!this.surfaces.hasOwnProperty(id)) continue;
                    for (const surface of this.surfaces[id]) {
                        if (!surface) continue;
                        pending.delete(surface.mat);
                        if (surface.lastGLMaterial) pending.delete(surface.lastGLMaterial);
                    }
                }
                for (const material of pending) material.dispose();
            } finally {
                this.retiringSurfaceMaterials = undefined;
            }
        });
    }

    /** Return the shape at its shapePosition, or undefined after removal. */
    public getShape(id: number): GLShape | GLVolumetricRender | undefined {
        return this.shapes[id] || undefined;
    }

    /**
     * Return surface object
     * @param {number} surf - surface id
     */
    public getSurface(surf: number) {
        return this.surfaces[surf];
    };

    /**
     * Remove surface with given ID. Unknown IDs are ignored.
     * @param {number} surf - surface id
     * @return {GLViewer} this viewer
     */
    public removeSurface(surf: number) {
        var surfArr = this.surfaces[surf];
        if (!surfArr) return this;
        delete this.surfaces[surf];
        this.cancelSurfaceJobs(surfArr);
        const retiredMaterials = new Set<Material>();
        for (var i = 0; i < surfArr.length; i++) {
            if (surfArr[i]) {
                retiredMaterials.add(surfArr[i].mat);
                if (surfArr[i].lastGLMaterial) retiredMaterials.add(surfArr[i].lastGLMaterial);
            }
            if (surfArr[i]) {
                if (surfArr[i].geo !== undefined) surfArr[i].geo.dispose();
                if (surfArr[i].lastGL) this.modelGroup.remove(surfArr[i].lastGL);
            }
        }
        this.disposeUnusedSurfaceMaterials(retiredMaterials);
        this.show();
        return this;
    };

    /** Remove all surfaces.
     **/
    public removeAllSurfaces() {
        const retiredMaterials = new Set<Material>();
        const surfaces = { ...this.surfaces };
        // Preserve the registry object, but detach the snapshot before disposal callbacks run.
        for (const id in surfaces) delete this.surfaces[id];
        for (var n in surfaces) {
            if (!surfaces.hasOwnProperty(n)) continue;
            var surfArr = surfaces[n];
            this.cancelSurfaceJobs(surfArr);
            for (var i = 0; i < surfArr.length; i++) {
                if (surfArr[i]) {
                    retiredMaterials.add(surfArr[i].mat);
                    if (surfArr[i].lastGLMaterial) retiredMaterials.add(surfArr[i].lastGLMaterial);
                }
                if (surfArr[i]) {
                    if (surfArr[i].geo !== undefined) surfArr[i].geo.dispose();
                    if (surfArr[i].lastGL) this.modelGroup.remove(surfArr[i].lastGL);
                }
            }
        }
        this.disposeUnusedSurfaceMaterials(retiredMaterials);
        this.show();
        return this;
    };

    /** return Jmol moveto command to position this scene */
    public jmolMoveTo() {
        var pos = this.modelGroup.position;
        // center on same position
        var ret = "center { " + (-pos.x) + " " + (-pos.y) + " " + (-pos.z)
            + " }; ";
        // apply rotation
        var q = this.rotationGroup.quaternion;
        ret += "moveto .5 quaternion { " + q.x + " " + q.y + " " + q.z
            + " " + q.w + " };";
        // zoom is tricky.. maybe i would be best to let callee zoom on
        // selection?
        // can either do a bunch of math, or maybe zoom to the center with a
        // fixed
        // but reasonable percentage

        return ret;
    };

    /** Return true after destroy() has permanently disposed this viewer. */
    public isDestroyed(): boolean {
        return this.destroyed === true;
    }

    /**
     * Permanently release this viewer's controls, timers, listeners, and graphics resources.
     * Repeated calls are harmless. Create a new viewer before doing further rendering or scene work.
     * Called automatically after removal of a previously connected container, unless autoDestroy is false.
     * Shared grid canvases remain until the last viewer is destroyed. A standalone
     * caller-supplied canvas is retained; generated canvases are removed.
     * @return {GLViewer} this viewer
     */
    public destroy(): GLViewer {
        if (this.destroyed) return this;
        this.destroyed = true;
        this.cancelInteractiveRender();
        this.interactiveMatricesDirty = false;
        this.removalObserver?.disconnect();
        clearTimeout(this.removalTimeout);
        this.removalObserver = this.removalTimeout = this.checkContainerRemoval = undefined;
        this.stopAnimate();
        for (const timer of this.motionTimers) clearTimeout(timer);
        this.motionTimers.clear();
        this.animated = 0;
        clearInterval(this.spinInterval);
        clearTimeout(this.hoverTimeout);
        clearTimeout(this.longTouchTimeout);
        this.touchHold = false;
        this.isDragging = false;
        this.dragStart = null;
        this.current_hover = null;
        for (const cancel of this.captureCancellations) cancel();
        this.captureCancellations.clear();
        this.callback = this.viewChangeCallback = this.stateChangeCallback = this.userContextMenuHandler = null;
        this.stateChangeListeners?.clear();
        this.divwatcher?.disconnect();
        this.intwatcher?.disconnect();
        this.divwatcher = this.intwatcher = undefined;
        this.eventBody?.removeEventListener('mouseup', this.onMouseUp);
        this.eventBody?.removeEventListener('touchend', this.onMouseUp);
        this.eventWindow?.removeEventListener('resize', this.onWindowResize);
        this.eventBody = this.eventWindow = undefined;
        const detached = this.detachCanvas();
        this.ui?.destroy();
        this.ui = undefined;

        for (const target of this.linkedViewers) target.linkedFrom?.delete(this);
        for (const source of this.linkedFrom || []) {
            source.linkedViewers = source.linkedViewers.filter(viewer => viewer !== this);
        }
        this.linkedViewers.length = 0;
        this.linkedFrom?.clear();
        if (this.viewers) {
            for (const row of this.viewers) {
                for (let i = 0; i < row.length; i++) if (row[i] === this) row[i] = null;
            }
        }
        this.viewers = undefined;
        for (const id of Object.keys(autoloadViewers)) {
            if (autoloadViewers[id] === this) delete autoloadViewers[id];
        }

        // removeAllLabels only detaches sprites; explicitly retire their textures too.
        this.removeLabels(this.labels.slice());
        this.clear();
        const pendingMaterials = this.pendingSurfaceMaterials;
        this.pendingSurfaceMaterials = new Set();
        for (const material of pendingMaterials) material.dispose();
        if (this.renderer?.ownPasses) this.renderer.ownPasses.length = 0;
        this.renderer?.dispose?.();
        if (detached?.remove) detached.canvas.remove();
        this.clickables.length = this.hoverables.length = this.contextMenuEnabledObjects.length = 0;
        this.renderer = this.scene = this.modelGroup = this.rotationGroup = null;
        this.container = null;
        this.config = {};
        return this;
    }

    /** Remove models, surfaces, labels, and shapes while keeping this viewer reusable.
     * For permanent cleanup of controls, timers, and graphics resources, use
     * {@link GLViewer#destroy}.
     * @return {GLViewer} This viewer.
     */
    public clear() {
        this.removeAllSurfaces();
        this.removeAllModels();
        this.removeAllLabels();
        this.removeAllShapes();
        this.show();
        return this;
    };

    // props is a list of objects that select certain atoms and enumerate
    // properties for those atoms
    /**
     * Add specified properties to all atoms matching input argument
     * @param {Object} props, either array of atom selectors with associated props, or function that takes atom and sets its properties
     * @param {AtomSelectionSpec} sel  - subset of atoms to work on - model selection must be specified here
         @example
         $3Dmol.get('../test_structs/b.sdf', function(data){
                  viewer.addModel(data,'sdf');
                  let props = [];
                  //make the atom index a property x
                  for(let i = 0; i < 8; i++) {
                    props.push({index:i,props:{'x':i}});
                  }
                  viewer.mapAtomProperties(props);
                  viewer.setStyle({sphere:{colorscheme:{gradient:'roygb',prop:'x',min:0,max:8}}});
                  viewer.zoomTo();
                  viewer.render();
                });
     */
    public mapAtomProperties(props, sel: AtomSelectionSpec) {
        sel = sel || {};
        var atoms = this.getAtomsFromSel(sel);

        if (typeof (props) == "function") {
            for (let a = 0, numa = atoms.length; a < numa; a++) {
                let atom = atoms[a];
                props(atom);
            }
        }
        else {
            for (let a = 0, numa = atoms.length; a < numa; a++) {
                var atom = atoms[a];
                for (let i = 0, n = props.length; i < n; i++) {
                    let prop = props[i];
                    if (prop.props) {
                        for (var p in prop.props) {
                            if (prop.props.hasOwnProperty(p)) {
                                // check the atom
                                if (this.atomIsSelected(atom, prop)) {
                                    if (!atom.properties)
                                        atom.properties = {};
                                    atom.properties[p] = prop.props[p];
                                }
                            }
                        }
                    }
                }
            }
        }
        return this;
    };


    /**
     * Link viewpoint changes from this viewer to another viewer.
     * This link is one-way: also call linkViewer on the other viewer for
     * bidirectional synchronization. Only the viewpoint is linked, not scene contents.
     * @param {GLViewer} otherviewer
     */
    public linkViewer(otherviewer: GLViewer) {
        if (this.destroyed || otherviewer.isDestroyed()) return this;
        this.flushInteractiveRender();
        otherviewer.flushInteractiveRender();
        if (this.destroyed || otherviewer.isDestroyed()) return this;
        this.linkedViewers.push(otherviewer);
        if (!otherviewer.linkedFrom) otherviewer.linkedFrom = new Set();
        otherviewer.linkedFrom.add(this);
        return this;
    };

    /**
     * Return the z distance between the model and the camera
     * @return {number} distance
     */
    public getPerceivedDistance() {
        return this.CAMERA_Z - this.rotationGroup.position.z;
    };

    /**
     * Set the distance between the model and the camera
     * Essentially zooming. Useful while stereo rendering.
     */
    public setPerceivedDistance(dist: number) {
        this.rotationGroup.position.z = this.CAMERA_Z - dist;
    };

    /**
     * Used for setting an approx value of eyeSeparation. Created for calling by StereoViewer object
     * @return {number} camera x position
     */
    public setAutoEyeSeparation(isright: boolean, x: number) {
        var dist = this.getPerceivedDistance();
        if (!x) x = 5.0;
        if (isright || this.camera.position.x > 0) //setting a value of dist*tan(x)
            this.camera.position.x = dist * Math.tan(Math.PI / 180.0 * x);
        else
            this.camera.position.x = -dist * Math.tan(Math.PI / 180.0 * x);
        this.camera.lookAt(new Vector3(0, 0, this.rotationGroup.position.z));
        return this.camera.position.x;
    };

    /**
     * Set the default cartoon quality for newly created models.  Default is 10.
     * Current models are not affected.
     * @param {number} val - Quality; higher values increase rendering resolution.
     */
    public setDefaultCartoonQuality(val: number) {
        this.config.cartoonQuality = val;
    };

}


/**
 * Create and initialize an appropriate viewer at supplied HTML element using specification in config
 * @param {HTMLElement|Object|string} element - Container element, jQuery object,
 * or element ID without a leading "#". Give the container a nonzero width and height.
 * @param {ViewerSpec} [config] Viewer configuration
 * @return {GLViewer|undefined} The viewer, or undefined if the container element is not found.
 * @throws {string} If viewer construction fails.
 * @example
   var viewer = $3Dmol.createViewer(
     'gldiv', //id of div to create canvas in
     {
       defaultcolors: $3Dmol.elementColors.rasmol,
       backgroundColor: 'black'
     }
   );
 *
 */
export function createViewer(element, config?: ViewerSpec) {
    element = getElement(element);
    if (!element) return;

    config = config || {};
    //try to create the  viewer
    try {
        var viewer = new GLViewer(element, config);
        return viewer;
    }
    catch (e) {
        throw "error creating viewer: " + e;
    }
};

/**
 * Create a grid of viewers that share one WebGL canvas.
 * Access panels as viewers[row][column], with row zero at the top and column
 * zero at the left. Supply positive integer rows and cols in config.
 * A PNG captured from any panel includes the whole shared canvas.
 * @param {HTMLElement|Object|string} element - Container element, jQuery object,
 * or element ID without a leading "#".
 * @param {ViewerGridSpec} [config] - grid configuration
 * @param {ViewerSpec} [viewer_config] - Viewer specification to apply to all subviewers
 * @return {GLViewer[][]|undefined} A 2D array of viewers, or undefined if the container is not found.
 * @example
   var viewers = $3Dmol.createViewerGrid(
     'gldiv', //id of div to create canvas in
     {
       rows: 2,
       cols: 2,
       control_all: true  //mouse controls all viewers
     },
     { backgroundColor: 'lightgrey' }
   );
   $3Dmol.get('data/1jpy.cif', function(data) {
     var viewer = viewers[0][0];
     viewer.addModel(data,'cif');
     viewer.setStyle({sphere:{}});
     viewer.zoomTo();
     viewer.render( );

     viewer = viewers[0][1];
     viewer.addModel(data,'cif');
     viewer.setStyle({stick:{}});
     viewer.zoomTo();
     viewer.render( );

     viewer = viewers[1][0];
     viewer.addModel(data,'cif');
     viewer.setStyle({cartoon:{color:'spectrum'}});
     viewer.zoomTo();
     viewer.render( );

     viewer = viewers[1][1];
     viewer.addModel(data,'cif');
     viewer.setStyle({cartoon:{colorscheme:'chain'}});
     viewer.zoomTo();
     viewer.render();


   });

 */
export function createViewerGrid(element, config: ViewerGridSpec = {}, viewer_config: ViewerSpec = {}) {
    element = getElement(element);
    if (!element) return;

    var viewers = [];
    //create canvas
    var canvas = document.createElement('canvas');

    viewer_config.rows = config.rows;
    viewer_config.cols = config.cols;
    viewer_config.control_all = config.control_all != undefined ? config.control_all : false;
    element.appendChild(canvas);

    //try to create the  viewer
    try {
        for (var r = 0; r < config.rows; r++) {
            var row = [];
            for (var c = 0; c < config.cols; c++) {
                viewer_config.row = r;
                viewer_config.col = c;
                viewer_config.canvas = canvas;
                viewer_config.viewers = viewers;
                viewer_config.control_all = config.control_all;
                var viewer = createViewer(element, extend({}, viewer_config));
                row.push(viewer);
            }
            viewers.unshift(row); //compensate for weird ordering in renderer
        }
    } catch (e) {
        throw "error creating viewer grid: " + e;
    }

    return viewers;
};


/* StereoViewer for stereoscopic viewing
* @param {Object | string} element - Either HTML element or string identifier
*
*/
export function createStereoViewer(element) {
    var that = this;
    element = getElement(element);
    if (!element) return;

    var viewers = createViewerGrid(element, { rows: 1, cols: 2, control_all: true });

    this.glviewer1 = viewers[0][0];
    this.glviewer2 = viewers[0][1];

    this.glviewer1.setAutoEyeSeparation(false);
    this.glviewer2.setAutoEyeSeparation(true);

    this.glviewer1.linkViewer(this.glviewer2);
    this.glviewer2.linkViewer(this.glviewer1);

    var methods = Object.getOwnPropertyNames(this.glviewer1.__proto__) //get all methods of glviewer object
        .filter(function (property) {
            return typeof that.glviewer1[property] == 'function';
        });

    for (var i = 0; i < methods.length; i++) { //create methods of the same name
        this[methods[i]] = (function (method) {
            return function () {
                var m1 = this.glviewer1[method].apply(this.glviewer1, arguments);
                var m2 = this.glviewer2[method].apply(this.glviewer2, arguments);
                return [m1, m2];
            };
        })(methods[i]);
    }

    //special cased methods
    this.setCoordinates = function (models, data, format) { //for setting the coordinates of the models
        for (var i = 0; i < models.length; i++) {
            models[i].setCoordinates(data, format);
        }
    };

    this.surfacesFinished = function () {
        return this.glviewer1.surfacesFinished() && this.glviewer2.surfacesFinished();
    };

    this.isAnimated = function () {
        return this.glviewer1.isAnimated() || this.glviewer2.isAnimated();
    };

    this.render = function (callback) {
        this.glviewer1.render();
        this.glviewer2.render();
        if (callback) {
            callback(this); //call only once
        }
    };

    this.getCanvas = function () {
        return this.glviewer1.getCanvas(); //same for both
    };

};


/**
 * Outline style configuration parameters
 */
export interface OutlineStyle {
    /** Width of the outline */
    width?: number;
    /** Color of the outline */
    color?: ColorSpec;
    /** Maximum width in screen pixels of outline. */
    maxpixels?: number;
}

/**
 * AmbientOcclusion style configuration parameters
 */
export interface AmbientOcclusionStyle {
    /** Strength (darkness) of shading (default 1.0) */
    strength?: number;
    /** Radius (in Angstroms) used to detect occlusions (default 5.0). */
    radius?: number;
}

/**
 * View style configuration
 */
export interface ViewStyle {
    /** Effect names: "outline", "ambientOcclusion", or both in one string.
     * An empty string or "none" disables both effects. */
    style?: string;
    /** Ambient occlusion strength (darkness) of shading (default 1.0) */
    strength?: number;
    /** Ambient occlusion radius (in Angstroms) used to detect occlusions (default 5.0). */
    radius?: number;
    /** Width of the outline */
    width?: number;
    /** Color of the outline */
    color?: ColorSpec;
}
/**
 * GLViewer input specification
 */
export interface ViewerSpec {
    /**
     * Creation-time mouse navigation preset or exact button/modifier overrides.
     * Defaults to the existing 3Dmol controls. Named presets include pymol,
     * chimerax, chimera, jmol (jsmol), and molstar; none disables mouse navigation.
     * Touchscreen gestures, picking and hover callbacks are independent.
     * @see MouseControlSpec
     */
    mouseControls?: MouseControlConfig;
    /**
     * Automatically destroy the viewer when its previously connected container is removed.
     * Defaults to true. Cleanup is deferred to the next timer task so synchronous and
     * microtask reparenting is safe. Initially detached containers remain usable until mounted.
     * Set false to keep a viewer detached across tasks; call destroy() when finished with it.
     */
    autoDestroy?: boolean;
    /** Callback function to be executed with this viewer after setup is complete */
    callback?: (viewer: ViewerSpec) => void;
    /** Default atom colors as element-symbol-to-color mappings for models in this viewer. */
    defaultcolors?: Record<string, ColorSpec>;
    /**
     * Whether to disable the built-in mouse and touch handlers (default false).
     * If you want to use your own mouse handlers, set this then bind your handlers to the canvas object.
                  The default 3Dmol.js handlers are available for use:
                  'mousedown touchstart': viewer._handleMouseDown,
                  'DOMMouseScroll mousewheel': viewer._handleMouseScroll
                  'mousemove touchmove': viewer._handleMouseMove
     */
    nomouse?: boolean | string;
    /** Canvas background color, default "#ffffff". */
    backgroundColor?: string;
    /** Canvas background opacity from 0 (transparent) to 1 (opaque), default 1. */
    backgroundAlpha?: number;
    /** Initial camera x coordinate in model units, default 0; used for stereo views. */
    camerax?: number | string;
    /** Delay in milliseconds before a hover callback, default 500. */
    hoverDuration?: number;
    /** id of the canvas */
    id?: string;
    /** Default cartoon quality for new models, default 10. Higher values increase resolution. */
    cartoonQuality?: number;
    /** Internal grid row, counted from the bottom; set by {@link createViewerGrid}. */
    row?: number;
    /** Internal grid column; set by {@link createViewerGrid}. */
    col?: number;
    /** Grid row count; normally supplied through {@link ViewerGridSpec}. */
    rows?: number;
    /** Grid column count; normally supplied through {@link ViewerGridSpec}. */
    cols?: number;
    /** Existing canvas to use. Grid viewers share the canvas created by {@link createViewerGrid}. */
    canvas?: HTMLCanvasElement;
    viewers?: GLViewer[];
    /** Minimum model extent used by zoomTo(), in model units; default 5. */
    minimumZoomToDistance?: number;
    /** Minimum camera-to-model distance for zoom controls; unset means no lower limit. */
    lowerZoomLimit?: number;
    /** Maximum camera-to-model distance for zoom controls; unset means no upper limit. */
    upperZoomLimit?: number;
    /** Enable antialiasing, default true. */
    antialias?: boolean;
    /** Render upscaled to 2x resolution. Defaults to antialiasing setting. Ignored for Retina displays. */
    upscale?: boolean;
    /** Apply mouse controls to all panels in a viewer grid, default false. */
    control_all?: boolean;
    /** Orthographic instead of perspective rendering. Default false. */
    orthographic?: boolean;
    /** Disable fog, default to false */
    disableFog?: boolean;
    /** outline or ambientOcclusion **deprecated** */
    style?: string;
    /** Outline parameters */
    outline?: OutlineStyle;
    /** Ambient occlusion settings */
    ambientOcclusion?: AmbientOcclusionStyle;
    /**
     * Choose `single` (default), `weighted`, `hybrid`, or `exact`.
     * See {@link GLViewer#setTransparencyMode} for behavior and GPU requirements.
     */
    transparencyMode?: TransparencyMode;
    /** Number of front layers to peel in hybrid mode only. Defaults to 2.
     * See {@link GLViewer#setDepthPeelLayers}. */
    depthPeelLayers?: number;

};

/**
 * Grid GLViewer input specification
 */
export interface ViewerGridSpec {
    /** Positive integer number of rows; required when creating a grid. */
    rows?: number;
    /** Positive integer number of columns; required when creating a grid. */
    cols?: number;
    /** if true, mouse events are linked */
    control_all?: boolean;
};


/**
 * @example
 * var setStyles = function(volumedata){
 *  var data = new $3Dmol.VolumeData(volumedata, "cube");
 *  viewer.addSurface("VDW", {opacity:0.85, voldata: data, volscheme: new $3Dmol.Gradient.RWB(-10,10)},{chain:'A'});
 *  viewer.mapAtomProperties($3Dmol.applyPartialCharges);
 *  viewer.addSurface($3Dmol.SurfaceType.SAS, {map:{prop:'partialCharge',scheme:new $3Dmol.Gradient.RWB(-.05,.05)}, opacity:1.0},{chain:'B'});
 *  viewer.addSurface($3Dmol.SurfaceType.VDW, {opacity:0.85,voldata: data, color:'red'},{chain:'C'});
 *  viewer.addSurface($3Dmol.SurfaceType.SAS, {opacity:0.85,voldata: data, colorscheme:'greenCarbon'},{chain:'D'});
 *  viewer.render();
 * };
 * $3Dmol.download("pdb:4DLN",viewer,{},function(){
 *   $.get("data/1fas.cube",setStyles);
 * });
 */
export interface SurfaceStyleSpec {
    /** one sided material - back is transparent */
    onesided?: boolean;
    /** sets the transparency: 0 to hide, 1 for fully opaque */
    opacity?: number;
    /** element based coloring */
    colorscheme?: ColorschemeSpec;
    /** fixed coloring, overrides colorscheme */
    color?: ColorSpec;
    /** volumetric data for vertex coloring, can be VolumeData object or raw data if volformat is specified */
    voldata?: VolumeData;
    /** Gradient for mapping volumetric values to vertex colors, or a builtin gradient description with gradient, min, max, and optional mid fields. */
    volscheme?: Gradient;
    /** format of voldata if not a {VolumeData} object */
    volformat?: string;
    /** Display as wireframe */
    wireframe?: boolean;
    /* specifies a numeric atom property (prop) and color mapping (scheme) such as {@link $3Dmol.Gradient.RWB}.  Deprecated, use colorscheme instead. */
    map?: Record<string, unknown>
};


/** Style specification for a unit cell shape. */
export interface UnitCellStyleSpec {
    /** line style used to draw box */
    box?: LineStyleSpec;
    /** arrow specification of the "a" axis */
    astyle?: ArrowSpec;
    /** arrow specification of the "b" axis */
    bstyle?: ArrowSpec;
    /** arrow specification of the "c" axis */
    cstyle?: ArrowSpec;
    /** label for "a" axis */
    alabel?: string;
    /** label style for a axis */
    alabelstyle?: LabelSpec;
    /** label for "b" axis */
    blabel?: string;
    /** label style for b axis */
    blabelstyle?: LabelSpec;
    /** label for "c" axis */
    clabel?: string;
    /** label style for c axis */
    clabelstyle?: LabelSpec;
}

/** Fog specification. */
export interface FogSpec {
    /** Fraction within the slab where fog starts to be linearly added. Default 0.4. */
    fogStart?: number;
    /** Fraction within the slab where fog ends (nothing visible after this point). Default 1.0. */
    fogEnd?: number;
}
