/**
 * Simplified webGL renderer
 */

import { Camera } from "./Camera";
import { DoubleSide, BackSide } from "./constants/Sides";
import {
  UnsignedByteType,
  RGBAFormat,
  NearestFilter,
} from "./constants/TextureConstants";
import { Light } from "./core";
import type { Geometry, Texture } from "./core";
import type { Material } from "./materials";
import { Color } from "../colors";
import {
  MeshOutlineMaterial,
  SphereImposterOutlineMaterial,
  StickImposterOutlineMaterial,
} from "./materials";
import { Matrix4, Vector3, Matrix3 } from "./math";
import { Mesh, Line, Sprite } from "./objects";
import { ShaderLib, ShaderUtils } from "./shaders";
import { SpritePlugin } from "./SpritePlugin";
import { disposeMaterials } from "./disposeObjectResources";

// share a single offscreen renderer across all Renderers 
var _offscreen_singleton = null;
var _gl_singleton = null;

// NEARLY SOLID ATOMS DRAW FIRST (issue #166, see unrollBufferMaterial): on the per-atom alpha
// path, a sphere or stick imposter at or above this opacity is drawn before the translucent
// pass, writing depth, so it hides what lies behind it. The cost: what lies behind such an atom
// loses the up-to-10% it would have shown through.
const ALPHA_DEPTH_CUT = 0.9;
const ALPHA_PRIMED_SHADERS = new Set(["sphereimposter", "stickimposter"]);


export class Renderer {
  row: any;
  col: any;
  rows: any;
  cols: any;
  context = null;
  devicePixelRatio = 1.0; //set in setSize
  domElement: HTMLCanvasElement;

  // scene graph
  sortObjects = true;
  autoUpdateObjects = true;
  autoUpdateScene = true;

  // info
  info = {
    memory: {
      programs: 0,
      geometries: 0,
      textures: 0,
    },
    render: {
      calls: 0,
      vertices: 0,
      faces: 0,
      points: 0,
    },
  };

  // webgl rednering context
  private _gl: WebGLRenderingContext | WebGL2RenderingContext;
  private _offscreen: OffscreenCanvas = null;
  private _bitmap: ImageBitmapRenderingContext = null;
  // internal properties
  private _disposed = false;
  private _geometries?: Set<Geometry>;
  private _materials?: Set<Material>;
  private _textures?: Set<Texture>;
  private _programs = [];
  private _programs_counter = 0;
  private _webglversion = 1;
  // internal state cache
  private _currentProgram = null;
  private _currentMaterialId = -1;
  private _currentGeometryGroupHash = null;
  private _currentCamera = null;
  private _geometryGroupCounter = 0;
  // GL state cache
  private _oldDoubleSided = -1 as number | boolean;
  private _oldFlipSided = -1 as number | boolean;
  private _oldDepthTest = -1;
  private _oldDepthWrite = -1;
  private _oldPolygonOffset = null;
  private _oldLineWidth = null;
  private _viewportWidth = 0;
  private _viewportHeight = 0;
  private _currentWidth = 0;
  private _currentHeight = 0;
  private _enabledAttributes = {};
  // camera matrices cache
  private _vector3 = new Vector3();
  private _worldInverse = new Matrix4();
  private _projInverse = new Matrix4();
  private _textureMatrix = new Matrix4();
  private _fullProjModelMatrix = new Matrix4();
  private _fullProjModelMatrixInv = new Matrix4();
  // Directional light arrays used by the shaders.
  private _direction = new Vector3();
  private _lightsNeedUpdate = true;
  private _lights = {
    directional: {
      colors: [],
      positions: [],
    },
  };

  sprites = new SpritePlugin();

  //screensshader related variables
  private _screenshader = null;
  private _AOshader = null;
  private _blurshader = null;
  private _vertexattribpos = null;
  private _aovertexattribpos = null;
  private _blurvertexattribpos = null;
  private _screenQuadVBO = null;

  //framebuffer variables
  private _fb = null;
  private _framebufferWidth = -1;
  private _framebufferHeight = -1;
  private _targetTexture = null;
  private _depthTexture = null;
  private _shadingTexture = null;
  private _scratchTexture = null;
  private _canvas: any;
  private _precision: any;
  private _alpha: any;
  private _premultipliedAlpha: any;
  private _antialias: any;
  private _upscale: boolean | null = null;
  private _preserveDrawingBuffer: any;
  private _clearColor: Color;
  private _clearAlpha: any;
  private _outlineMaterial: MeshOutlineMaterial;
  private _outlineSphereImposterMaterial: SphereImposterOutlineMaterial;
  private _outlineStickImposterMaterial: StickImposterOutlineMaterial;
  private _outlineEnabled: boolean;
  private _AOEnabled: boolean;
  private _AOstrength: number = 1.0;
  private _AOradius: number = 5.0;
  private _extInstanced: any;
  private _extFragDepth: ReturnType<WebGL2RenderingContext["getExtension"]>;
  private _extFloatLinear: ReturnType<WebGL2RenderingContext["getExtension"]>;
  private _extColorBufferFloat: ReturnType<WebGL2RenderingContext["getExtension"]>;

  private SHADE_TEXTURE: number = 3;

  constructor(parameters) {
    parameters = parameters || {};
    this.row = parameters.row;
    this.col = parameters.col;
    this.rows = parameters.rows;
    this.cols = parameters.cols;
    this._canvas =
      parameters.canvas !== undefined
        ? parameters.canvas
        : document.createElement("canvas");
    this._precision =
      parameters.precision !== undefined ? parameters.precision : "highp";
    this._alpha = parameters.alpha !== undefined ? parameters.alpha : true;
    this._premultipliedAlpha =
      parameters.premultipliedAlpha !== undefined
        ? parameters.premultipliedAlpha
        : true;
    this._antialias = parameters.antialias !== undefined ? parameters.antialias : false;
    this._upscale = parameters.upscale !== undefined ? parameters.upscale : this._antialias;

    this._preserveDrawingBuffer =
      parameters.preserveDrawingBuffer !== undefined
        ? parameters.preserveDrawingBuffer
        : false;
    this._clearColor =
      parameters.clearColor !== undefined
        ? new Color(parameters.clearColor)
        : new Color(0x000000);
    this._clearAlpha =
      parameters.clearAlpha !== undefined ? parameters.clearAlpha : 0;
    this._outlineMaterial = new MeshOutlineMaterial(parameters.outline);
    this._outlineSphereImposterMaterial = new SphereImposterOutlineMaterial(
      parameters.outline
    );
    this._outlineStickImposterMaterial = new StickImposterOutlineMaterial(
      parameters.outline
    );
    this._outlineEnabled = !!parameters.outline;
    this._AOEnabled = !!parameters.ambientOcclusion;
    if (parameters.ambientOcclusion && typeof (parameters.ambientOcclusion.strength) !== 'undefined') {
      this._AOstrength = parseFloat(parameters.ambientOcclusion.strength);
    }
    if (this._AOstrength == 0) {
      this._AOEnabled = false;
    }
    if (parameters.ambientOcclusion && typeof (parameters.ambientOcclusion.radius) !== 'undefined') {
      this._AOradius = parseFloat(parameters.ambientOcclusion.radius);
    }

    this.domElement = this._canvas;
    this._canvas.id = parameters.id;

    if (parameters.containerWidth == 0 || parameters.containerHeight == 0) {
      return; //start lost
    }
    this.initGL();
    this.setDefaultGLState();

    this.context = this._gl;
    if (this.isWebGL1()) {
      this._extInstanced = this._gl.getExtension("ANGLE_instanced_arrays");
    } else { //no longer an extension, wrap
      this._extInstanced = {
        vertexAttribDivisorANGLE: (this._gl as WebGL2RenderingContext).vertexAttribDivisor.bind(this._gl),
        drawElementsInstancedANGLE: (this._gl as WebGL2RenderingContext).drawElementsInstanced.bind(this._gl),
      };
    }
    this._extFragDepth = this._gl.getExtension("EXT_frag_depth");
    this._extFloatLinear = this._gl.getExtension("OES_texture_float_linear");
    this._extColorBufferFloat = this._gl.getExtension("EXT_color_buffer_float");

    this.sprites.init(this);
  }

  // API

  /** Release this renderer's GPU resources without losing a shared context or removing its canvas. */
  dispose() {
    if (this._disposed) return;
    this._disposed = true;

    // Scene owners may already have queued material disposal for a later microtask.
    // Detach our listeners and release allocations now; those later events remain harmless.
    for (const geometry of this._geometries || []) this.onGeometryDispose({ target: geometry });
    for (const texture of this._textures || []) this.onTextureDispose({ target: texture });
    for (const material of this._materials || []) this.onMaterialDispose({ target: material });
    disposeMaterials([
      this._outlineMaterial,
      this._outlineSphereImposterMaterial,
      this._outlineStickImposterMaterial,
    ]);
    this.sprites.dispose();

    if (this._gl) {
      for (const entry of this._programs) this._gl.deleteProgram(entry.program);
      for (const texture of [this._targetTexture, this._depthTexture, this._shadingTexture, this._scratchTexture]) {
        if (texture) this._gl.deleteTexture(texture);
      }
      if (this._screenQuadVBO) this._gl.deleteBuffer(this._screenQuadVBO);
      if (this._fb) this._gl.deleteFramebuffer(this._fb);
    }
    this._programs = [];
    this._screenshader = this._AOshader = this._blurshader = null;
    this._targetTexture = this._depthTexture = this._shadingTexture = this._scratchTexture = null;
    this._screenQuadVBO = this._fb = null;
    this._framebufferWidth = this._framebufferHeight = -1;
    this._outlineMaterial = this._outlineSphereImposterMaterial = this._outlineStickImposterMaterial = null;
    this._currentProgram = this._currentCamera = this._currentGeometryGroupHash = null;
    this._currentMaterialId = -1;
    this._sortKeys = null;
    this._sortOrder.length = 0;
    this.info.memory.programs = this.info.memory.geometries = this.info.memory.textures = 0;
    this._extInstanced = this._extFragDepth = this._extFloatLinear = this._extColorBufferFloat = null;
    this.context = this._gl = this._offscreen = this._bitmap = null;
  }

  supportedExtensions() {
    return {
      supportsAIA: Boolean(this._extInstanced),
      supportsImposters: Boolean(this._extFragDepth) || !this.isWebGL1(),
      regen: false
    };
  }

  getContext() {
    return this._gl;
  }

  getCanvas() {
    return this._canvas;
  }

  isLost() {
    return this._disposed || this._gl == null || this._gl.isContextLost();
  }

  getPrecision() {
    return this._precision;
  }

  setClearColorHex(hex, alpha) {
    this._clearColor.setHex(hex);
    this._clearAlpha = alpha;
    if (!this.isLost()) {
      this._gl.clearColor(this._clearColor.r, this._clearColor.g, this._clearColor.b, this._clearAlpha);
    }
  }

  enableOutline(parameters) {
    if (this._disposed) return;
    disposeMaterials([
      this._outlineMaterial,
      this._outlineSphereImposterMaterial,
      this._outlineStickImposterMaterial,
    ]);
    this._outlineMaterial = new MeshOutlineMaterial(parameters);
    this._outlineSphereImposterMaterial = new SphereImposterOutlineMaterial(
      parameters
    );
    this._outlineStickImposterMaterial = new StickImposterOutlineMaterial(
      parameters
    );
    this._outlineEnabled = true;
  }

  disableOutline() {
    this._outlineEnabled = false;
  }

  enableAmbientOcclusion(parameters) {
    if (parameters) {
      if (parameters.strength !== undefined) this._AOstrength = parameters.strength;
      if (parameters.radius !== undefined) this._AOradius = parameters.radius;
      else if (parameters.scale !== undefined) this._AOradius = parameters.scale;
    }
    this._AOEnabled = this._AOstrength > 0;
  }

  disableAmbientOcclusion() {
    this._AOEnabled = false;
  }

  setViewport() {
    if (this._disposed) return;
    if (this._offscreen) {
      // The offscreen canvas is shared: another viewer may have changed its size.
      if (this._offscreen.width !== this._canvas.width) this._offscreen.width = this._canvas.width;
      if (this._offscreen.height !== this._canvas.height) this._offscreen.height = this._canvas.height;
    }
    if (
      this.rows != undefined &&
      this.cols != undefined &&
      this.row != undefined &&
      this.col != undefined
    ) {
      //note that drawingBuffer may be smaller than the requested width
      //for large canvases
      if(!this.isLost()) {
        var wid = this._gl.drawingBufferWidth / this.cols;
        var hei = this._gl.drawingBufferHeight / this.rows;            
        this._viewportWidth = wid;
        this._viewportHeight = hei;
        this._gl.enable(this._gl.SCISSOR_TEST);
        this._gl.scissor(wid * this.col, hei * this.row, wid, hei);
        this._gl.viewport(wid * this.col, hei * this.row, wid, hei);
      }
    }
  }

  setSize(width, height) {
    if (this._disposed) return;
    //zooming (in the browser) changes the pixel ratio and width/height
    this.devicePixelRatio =
      window.devicePixelRatio !== undefined ? window.devicePixelRatio : 1;
    //with antialiasing on, render at double rsolution to eliminate jaggies
    //don't do it with high resolution displays
    if (this._upscale && this.devicePixelRatio < 2.0) this.devicePixelRatio = 2.0;
    this._canvas.width = width * this.devicePixelRatio;
    this._canvas.height = height * this.devicePixelRatio;
    this._canvas.style.width = width + "px";
    this._canvas.style.height = height + "px";

    if (
      this.rows != undefined &&
      this.cols != undefined &&
      this.row != undefined &&
      this.col != undefined
    ) {
      if (!this.isLost()) {
        this._viewportWidth = this._gl.drawingBufferWidth /this.cols;
        this._viewportHeight = this._gl.drawingBufferHeight/this.rows;
      }

      this.setViewport();
    } else {
      this._viewportWidth = this._canvas.width;
      this._viewportHeight = this._canvas.height;

      if (!this.isLost()) {
        this._gl.viewport(0, 0, this._gl.drawingBufferWidth, this._gl.drawingBufferHeight);
      }
    }

    this.initFrameBuffer();
  }

  clear(color, depth, stencil) {
    if (this._disposed) return;
    var bits = 0;
    if (color === undefined || color) bits |= this._gl.COLOR_BUFFER_BIT;
    if (depth === undefined || depth) bits |= this._gl.DEPTH_BUFFER_BIT;
    if (stencil === undefined || stencil) bits |= this._gl.STENCIL_BUFFER_BIT;
    this._gl.clear(bits);
  }

  setMaterialFaces(material, reflected) {
    var doubleSided = material.side === DoubleSide;
    var flipSided = material.side === BackSide;

    if (!material.imposter)
      // Ignore reflection with imposters
      flipSided = reflected ? !flipSided : flipSided;

    if (this._oldDoubleSided !== doubleSided) {
      if (doubleSided) {
        this._gl.disable(this._gl.CULL_FACE);
      } else {
        this._gl.enable(this._gl.CULL_FACE);
      }

      this._oldDoubleSided = doubleSided;
    }

    if (this._oldFlipSided !== flipSided) {
      if (flipSided) {
        this._gl.frontFace(this._gl.CW);
      } else {
        this._gl.frontFace(this._gl.CCW);
      }

      this._oldFlipSided = flipSided;
    }

    this._gl.cullFace(this._gl.BACK);
  }

  setDepthTest(depthTest) {
    if (this._oldDepthTest !== depthTest) {
      if (depthTest) {
        this._gl.enable(this._gl.DEPTH_TEST);
      } else {
        this._gl.disable(this._gl.DEPTH_TEST);
      }

      this._oldDepthTest = depthTest;
    }
  }

  setDepthWrite(depthWrite) {
    if (this._oldDepthWrite !== depthWrite) {
      this._gl.depthMask(depthWrite);
      this._oldDepthWrite = depthWrite;
    }
  }

  setBlending(blending) {
    if (!blending) {
      this._gl.disable(this._gl.BLEND);
    } else {
      this._gl.enable(this._gl.BLEND);
      this._gl.blendEquationSeparate(this._gl.FUNC_ADD, this._gl.FUNC_ADD);
      this._gl.blendFuncSeparate(
        this._gl.SRC_ALPHA,
        this._gl.ONE_MINUS_SRC_ALPHA,
        this._gl.ONE,
        this._gl.ONE_MINUS_SRC_ALPHA
      );
    }
  }

  // TODO: need to set up shader attributes and uniforms as attributes on
  // material object after attaching prgm
  // We need to attach appropriate uniform variables to material after shaders
  // have been chosen
  initMaterial(material, lights, fog, objects) {
    if (this._disposed) return;
    material.addEventListener("dispose", this.onMaterialDispose);
    (this._materials ||= new Set()).add(material);

    var parameters, shaderID;

    shaderID = material.shaderID;

    if (shaderID) {
      var shader = ShaderLib[shaderID];
      material.vertexShader = shader.vertexShader;
      material.fragmentShader = shader.fragmentShader;
      material.uniforms = ShaderUtils.clone(shader.uniforms);
      // TODO: set material uniforms to shader uniform variables

      if (material.shaded) {
        material.makeShaded(this.SHADE_TEXTURE);
      }
    }

    parameters = {
      wireframe: material.wireframe,
      fragdepth: material.imposter,
      volumetric: material.volumetric,
      shaded: material.shaded
    };

    material.program = this.buildProgram(
      material.fragmentShader,
      material.vertexShader,
      material.uniforms,
      parameters
    );
  }

  renderBuffer(camera, lights, fog, material, geometryGroup, object) {
    if (!material.visible) return;

    var program, attributes;

    // Sets up proper vertex and fragment shaders and attaches them to webGL
    // program
    // Also sets appropriate uniform variables
    program = this.setProgram(camera, lights, fog, material, object);
    if (!program) return;

    attributes = program.attributes;

    var updateBuffers = false,
      wireframeBit = material.wireframe ? 1 : 0,
      geometryGroupHash =
        geometryGroup.id * 0xffffff + program.id * 2 + wireframeBit;

    if (geometryGroupHash !== this._currentGeometryGroupHash) {
      this._currentGeometryGroupHash = geometryGroupHash;
      updateBuffers = true;
    }

    // rebind shader attributes to appropriate (and already initialized) gl
    // buffers
    if (updateBuffers) {
      this.disableAttributes();

      // Vertices
      if (attributes.position >= 0) {
        this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglVertexBuffer);
        this.enableAttribute(attributes.position);
        this._gl.vertexAttribPointer(attributes.position, 3, this._gl.FLOAT, false, 0, 0);
      }

      // Colors
      if (attributes.color >= 0) {
        this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglColorBuffer);
        this.enableAttribute(attributes.color);
        this._gl.vertexAttribPointer(attributes.color, 3, this._gl.FLOAT, false, 0, 0);
      }

      // Per-vertex alpha is optional; ordinary spheres and stick caps use constant 1.0.
      // The shared context can retain enabled arrays from another renderer that this
      // instance does not track, so explicitly disable the array before using a constant.
      if (attributes.alpha >= 0) {
        if (geometryGroup.__webglAlphaBuffer !== undefined) {
          this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglAlphaBuffer);
          this.enableAttribute(attributes.alpha);
          this._gl.vertexAttribPointer(attributes.alpha, 1, this._gl.FLOAT, false, 0, 0);
        } else {
          this._gl.disableVertexAttribArray(attributes.alpha);
          this._enabledAttributes[attributes.alpha] = false;
          this._gl.vertexAttrib1f(attributes.alpha, 1.0);
        }
      }

      // Normals
      if (attributes.normal >= 0) {
        this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglNormalBuffer);
        this.enableAttribute(attributes.normal);
        this._gl.vertexAttribPointer(attributes.normal, 3, this._gl.FLOAT, false, 0, 0);
      }

      // Offsets (Instanced only)
      if (attributes.offset >= 0) {
        this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglOffsetBuffer);
        this.enableAttribute(attributes.offset);
        this._gl.vertexAttribPointer(attributes.offset, 3, this._gl.FLOAT, false, 0, 0);
      }

      // Radii (Instanced only)
      if (attributes.radius >= 0) {
        this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglRadiusBuffer);
        this.enableAttribute(attributes.radius);
        this._gl.vertexAttribPointer(attributes.radius, 1, this._gl.FLOAT, false, 0, 0);
      }
    }

    // SORTED TRANSLUCENT PATH (issue #166): a mesh whose geometry carries per-vertex alpha
    // renders WITHOUT the depth-prime (see unrollBufferMaterial), so blending correctness
    // comes from draw order instead: sort the imposter quads back-to-front for the current
    // camera and re-upload the index buffer. Every quad's four vertices share the atom
    // center, so the sort key is one view-space z per quad, read off the vertex array.
    // Runs each frame -- the order is view-dependent; ~16k quads/group sorts in well under
    // a millisecond. (Groups sort independently; cross-group order is not guaranteed, the
    // same granularity limit the renderer's per-object sort already has.)
    if (
      material.transparent &&
      !material.alphaCut &&   // the nearly solid atoms write depth: no order needed
      object.geometry &&
      object.geometry.alpha &&
      geometryGroup.faceArray &&
      geometryGroup.__webglFaceBuffer !== undefined
    ) {
      this.sortAlphaQuads(geometryGroup, object);
      this._gl.bindBuffer(this._gl.ELEMENT_ARRAY_BUFFER, geometryGroup.__webglFaceBuffer);
      this._gl.bufferData(this._gl.ELEMENT_ARRAY_BUFFER, geometryGroup.faceArray, this._gl.DYNAMIC_DRAW);
    }

    // Render
    var faceCount, lineCount;
    // lambert shaders - draw triangles
    // TODO: make sure geometryGroup's face count is setup correctly
    if (object instanceof Mesh) {
      if (material.shaderID === "instanced") {
        var sphereGeometryGroup = material.sphere.geometryGroups[0];
        if (updateBuffers) {
          this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglVertexBuffer);
          this._gl.bufferData(
            this._gl.ARRAY_BUFFER,
            sphereGeometryGroup.vertexArray,
            this._gl.STATIC_DRAW
          );
          this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglNormalBuffer);
          this._gl.bufferData(
            this._gl.ARRAY_BUFFER,
            sphereGeometryGroup.normalArray,
            this._gl.STATIC_DRAW
          );
          this._gl.bindBuffer(
            this._gl.ELEMENT_ARRAY_BUFFER,
            geometryGroup.__webglFaceBuffer
          );
          this._gl.bufferData(
            this._gl.ELEMENT_ARRAY_BUFFER,
            sphereGeometryGroup.faceArray,
            this._gl.STATIC_DRAW
          );
        }

        faceCount = sphereGeometryGroup.faceidx;

        this._extInstanced.vertexAttribDivisorANGLE(attributes.offset, 1);
        this._extInstanced.vertexAttribDivisorANGLE(attributes.radius, 1);
        this._extInstanced.vertexAttribDivisorANGLE(attributes.color, 1);

        this._extInstanced.drawElementsInstancedANGLE(
          this._gl.TRIANGLES,
          faceCount,
          this._gl.UNSIGNED_SHORT,
          0,
          geometryGroup.radiusArray.length
        );

        this._extInstanced.vertexAttribDivisorANGLE(attributes.offset, 0);
        this._extInstanced.vertexAttribDivisorANGLE(attributes.radius, 0);
        this._extInstanced.vertexAttribDivisorANGLE(attributes.color, 0);
      } else if (material.wireframe) {
        lineCount = geometryGroup.lineidx;
        this.setLineWidth(material.wireframeLinewidth);

        if (updateBuffers)
          this._gl.bindBuffer(
            this._gl.ELEMENT_ARRAY_BUFFER,
            geometryGroup.__webglLineBuffer
          );

        this._gl.drawElements(this._gl.LINES, lineCount, this._gl.UNSIGNED_SHORT, 0);
      } else {
        faceCount = geometryGroup.faceidx;

        if (updateBuffers)
          this._gl.bindBuffer(
            this._gl.ELEMENT_ARRAY_BUFFER,
            geometryGroup.__webglFaceBuffer
          );
        this._gl.drawElements(this._gl.TRIANGLES, faceCount, this._gl.UNSIGNED_SHORT, 0);
      }

      this.info.render.calls++;
      this.info.render.vertices += faceCount;
      this.info.render.faces += faceCount / 3;
    }

    // basic shaders - draw lines
    else if (object instanceof Line) {
      lineCount = geometryGroup.vertices;

      this.setLineWidth(material.linewidth);
      this._gl.drawArrays(this._gl.LINES, 0, lineCount);

      this.info.render.calls++;
    }
  }

  /* clear out the shading textures */
  clearShading() {
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._shadingTexture,
      0
    );
    this.clear(false, true, false);
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._depthTexture,
      0
    );
  }

  private canRenderAmbientOcclusion(): boolean {
    return !!(this._fb && this._screenshader && this._AOshader && this._blurshader);
  }

  /* Setup the shading buffer to reflect desired shading (ambient occlusion) values.
    Only the matching object with materialType are considered. */
  setShading(scene, camera, materialType) {
    if (!this.canRenderAmbientOcclusion()) return;

    // Keep the first match for projection setup; prepare depth materials for all matches.
    let lights = scene.__lights;
    let fog = scene.fog;
    let firstObject = null;

    for (let i = 0, il = scene.__webglObjects.length; i < il; i++) {
      let webglObject = scene.__webglObjects[i];

      if (webglObject.render && webglObject[materialType]) {
        // Opaque depth materials are only needed when an AO pass actually runs.
        if (materialType === "opaque" && !webglObject.opaque.wireframe && !webglObject.opaqueDepth) {
          const depthMaterial = webglObject.opaque.clone();
          depthMaterial.opacity = 0.0;
          webglObject.opaqueDepth = depthMaterial;
        }
        if (firstObject === null) firstObject = webglObject.object;
      }
    }

    if (firstObject === null) return;

    //setup shading texture as depth buffer
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._shadingTexture,
      0
    );

    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.COLOR_ATTACHMENT0,
      this._gl.TEXTURE_2D,
      null, //don't write colors (can we do this?)
      0
    );

    //calculate depth map
    this.renderObjects(scene.__webglObjects, true, materialType + "Depth",
      camera, lights, fog, false);

    //detach so we can read and attach scratch
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._scratchTexture,
      0
    );
    this.clear(false, true, false);

    //perform AO calculation from depth map to scratch buffer

    // set screen shader and use it
    this._gl.useProgram(this._AOshader);
    this._currentProgram = this._AOshader;
    // disable depth test
    this.setDepthTest(-1);
    this.setDepthWrite(-1);

    let p_uniforms = this._AOshader.uniforms;
    this._gl.uniform1f(p_uniforms.total_strength, this._AOstrength);
    this._gl.uniform1f(p_uniforms.radius, this._AOradius);

    // Reuse the projection scratch matrices with the first matching object.
    this._fullProjModelMatrix.multiplyMatrices(camera.projectionMatrix, firstObject._modelViewMatrix);
    this._fullProjModelMatrixInv.getInverse(this._fullProjModelMatrix);
    this._gl.uniformMatrix4fv(
      p_uniforms.projectionMatrix,
      false,
      this._fullProjModelMatrix.elements
    );

    this._gl.uniformMatrix4fv(p_uniforms.projinv, false, this._fullProjModelMatrixInv.elements);


    // bind vertexarray buffer and texture
    this._gl.bindBuffer(this._gl.ARRAY_BUFFER, this._screenQuadVBO);
    this._gl.enableVertexAttribArray(this._aovertexattribpos);
    this._gl.vertexAttribPointer(this._aovertexattribpos, 2, this._gl.FLOAT, false, 0, 0);

    this._gl.activeTexture(this._gl.TEXTURE0);
    this._gl.bindTexture(this._gl.TEXTURE_2D, this._shadingTexture);

    // Draw 6 vertexes => 2 triangles:
    this._gl.drawArrays(this._gl.TRIANGLES, 0, 6);


    //perform blur from scratch to shading
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._shadingTexture,
      0
    );
    this.clear(false, true, false);

    this._gl.useProgram(this._blurshader);
    this._currentProgram = this._blurshader;
    this.setDepthTest(-1);
    this.setDepthWrite(-1);


    this._gl.bindBuffer(this._gl.ARRAY_BUFFER, this._screenQuadVBO);
    this._gl.enableVertexAttribArray(this._blurvertexattribpos);
    this._gl.vertexAttribPointer(this._blurvertexattribpos, 2, this._gl.FLOAT, false, 0, 0);

    this._gl.activeTexture(this._gl.TEXTURE0);
    this._gl.bindTexture(this._gl.TEXTURE_2D, this._scratchTexture);

    // Draw 6 vertexes => 2 triangles:
    this._gl.drawArrays(this._gl.TRIANGLES, 0, 6);

    //restore original depth, color
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.COLOR_ATTACHMENT0,
      this._gl.TEXTURE_2D,
      this._targetTexture,
      0
    );

    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._depthTexture,
      0
    );

  }

  render(scene, camera) {
    if (this._disposed) return;
    if (camera instanceof Camera === false) {
      console.error("Renderer.render: camera is not an instance of Camera.");
      return;
    }

    var i,
      il,
      webglObject,
      object,
      renderList,
      lights = scene.__lights,
      fog = scene.fog;

    // reset caching for this frame

    this._currentMaterialId = -1;
    this._lightsNeedUpdate = true;

    // update scene graph

    if (this.autoUpdateScene) scene.updateMatrixWorld();

    // update camera matrices
    // Pretty sure camera's parent is always going to be undefined for our
    // purposes...
    if (camera.parent === undefined) camera.updateMatrixWorld();

    camera.matrixWorldInverse.getInverse(camera.matrixWorld);

    if (this.isLost()) {
      return;
    }
    // update WebGL objects

    if (this.autoUpdateObjects) this.initWebGLObjects(scene);

    this.info.render.calls = 0;
    this.info.render.vertices = 0;
    this.info.render.faces = 0;
    this.info.render.points = 0;

    this._currentWidth = this._viewportWidth;
    this._currentHeight = this._viewportHeight;

    this.setViewport();
    this.setFrameBuffer();

    this._gl.clearColor(this._clearColor.r, this._clearColor.g, this._clearColor.b, this._clearAlpha);
    this.clear(true, true, true);

    // set matrices for regular objects (frustum culled)

    renderList = scene.__webglObjects;
    let hasvolumetric = false;
    let hasAO = this._AOEnabled;
    let lastMatrixObject = null;
    for (i = 0, il = renderList.length; i < il; i++) {
      webglObject = renderList[i];
      object = webglObject.object;

      webglObject.render = false;

      if (object.visible) {
        // addObject stores a mesh's geometry groups consecutively.
        if (object !== lastMatrixObject) {
          this.setupMatrices(object, camera);
          lastMatrixObject = object;
        }
        this.unrollBufferMaterial(webglObject);
        webglObject.render = true;
        if (webglObject.volumetric) hasvolumetric = true;
        if (webglObject.hasAO) hasAO = true;
      }
    }

    hasAO = hasAO && this.canRenderAmbientOcclusion();

    // set matrices for immediate objects

    // opaque pass (front-to-back order)

    this.setBlending(false);

    if (hasAO) {
      this.setShading(scene, camera, "opaque");
    }

    this.renderObjects(scene.__webglObjects, true, "opaque", camera, lights, fog, false);

    if (hasAO) {
      this.clearShading();
    }

    // Render embedded labels (sprites)
    this.renderSprites(scene, camera, false);

    // prime depth buffer with transparent objects
    this.renderObjects(scene.__webglObjects, true, "transparentDepth", camera, lights, fog, true);

    // transparent pass (back-to-front order)
    this.renderObjects(scene.__webglObjects, false, "transparent", camera, lights, fog, true);

    //volumetric is separate
    if (hasvolumetric && this._fb && this._screenshader) {
      //disconnect depth texture from framebuffer so we can read it
      this._gl.framebufferTexture2D(
        this._gl.FRAMEBUFFER,
        this._gl.DEPTH_ATTACHMENT,
        this._gl.TEXTURE_2D,
        null,
        0
      );

      this.renderObjects(scene.__webglObjects, false, "volumetric",
        camera, lights, fog, true);
    }

    this.renderFrameBuffertoScreen();
    this.setDepthTest(true);
    this.setDepthWrite(true);

    // Render floating labels (sprites)
    this.renderSprites(scene, camera, true);

    //if using offscreen render, copy final image
    if (this._bitmap) {
      const bitmap = this._offscreen.transferToImageBitmap();
      this._bitmap.transferFromImageBitmap(bitmap);
      bitmap.close();
    }
  }


  private resizeDepthTexture(texture: WebGLTexture, width: number, height: number) {
    this._gl.bindTexture(this._gl.TEXTURE_2D, texture);
    this._gl.texImage2D(
      this._gl.TEXTURE_2D,
      0,
      (this._gl as WebGL2RenderingContext).DEPTH_COMPONENT32F,
      width,
      height,
      0,
      this._gl.DEPTH_COMPONENT,
      this._gl.FLOAT,
      null
    );
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_MIN_FILTER, this._gl.NEAREST);
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_MAG_FILTER, this._gl.NEAREST);
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_WRAP_S, this._gl.CLAMP_TO_EDGE);
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_WRAP_T, this._gl.CLAMP_TO_EDGE);
  }

  // Texture storage belongs to this renderer, even when its GL context is shared.
  private resizeFrameBufferTextures(width: number, height: number) {
    if (width === this._framebufferWidth && height === this._framebufferHeight) return;

    //color texture
    this._gl.bindTexture(this._gl.TEXTURE_2D, this._targetTexture);
    this._gl.texImage2D(
      this._gl.TEXTURE_2D,
      0,
      this._gl.RGBA,
      width,
      height,
      0,
      this._gl.RGBA,
      this._gl.UNSIGNED_BYTE,
      null
    );
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_MIN_FILTER, this._gl.LINEAR);
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_MAG_FILTER, this._gl.LINEAR);
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_WRAP_S, this._gl.CLAMP_TO_EDGE);
    this._gl.texParameteri(this._gl.TEXTURE_2D, this._gl.TEXTURE_WRAP_T, this._gl.CLAMP_TO_EDGE);

    this.resizeDepthTexture(this._depthTexture, width, height);
    if (this._shadingTexture) {
      this.resizeDepthTexture(this._shadingTexture, width, height);
      this.resizeDepthTexture(this._scratchTexture, width, height);
    }
    this._framebufferWidth = width;
    this._framebufferHeight = height;
  }

  // Bind and clear every frame; resize texture storage only when needed.
  setFrameBuffer() {
    if (this._disposed) return;
    if (this.isWebGL1() || !this._fb) return;
    if (!this._screenshader) {
      // Keep ordinary geometry and labels visible if presentation fails.
      this._gl.bindFramebuffer(this._gl.FRAMEBUFFER, null);
      this._gl.viewport(0, 0, this._gl.drawingBufferWidth, this._gl.drawingBufferHeight);
      this._gl.scissor(0, 0, this._gl.drawingBufferWidth, this._gl.drawingBufferHeight);
      this.setViewport(); // Restore the appropriate cell for a viewer grid.
      return;
    }
    let width = this._viewportWidth;
    let height = this._viewportHeight;

    //when using framebuffer, always draw from origin, will shift the viewport when we render
    this._gl.enable(this._gl.SCISSOR_TEST);
    this._gl.scissor(0, 0, width, height);
    this._gl.viewport(0, 0, width, height);

    this.resizeFrameBufferTextures(width, height);

    //bind fb
    this._gl.bindFramebuffer(this._gl.FRAMEBUFFER, this._fb);
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.COLOR_ATTACHMENT0,
      this._gl.TEXTURE_2D,
      this._targetTexture,
      0
    );
    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._shadingTexture,
      0
    );
    this.setDepthWrite(true); // Reused depth storage must be cleared even after a non-writing pass.
    this._gl.clearDepth(1);
    this._gl.clear(this._gl.DEPTH_BUFFER_BIT);  //shading all ones

    this._gl.framebufferTexture2D(
      this._gl.FRAMEBUFFER,
      this._gl.DEPTH_ATTACHMENT,
      this._gl.TEXTURE_2D,
      this._depthTexture,
      0
    );
  }

  // Allocate once; setFrameBuffer resizes texture storage for the current viewport.
  // Explicit initialization retries only missing postprocessing programs.
  initFrameBuffer() {
    if (this._disposed) return;
    // only needed/works with webgl2
    if (this.isWebGL1()) return;

    if (!this._fb) {
      this._framebufferWidth = this._framebufferHeight = -1;
      let width = this._viewportWidth;
      let height = this._viewportHeight;

      //when using framebuffer, always draw from origin, will shift the viewport when we render
      this._gl.enable(this._gl.SCISSOR_TEST);
      this._gl.scissor(0, 0, width, height);
      this._gl.viewport(0, 0, width, height);

      //create textures and frame buffer, will be initialized in setFrameBuffer
      this._targetTexture = this._gl.createTexture();
      this._depthTexture = this._gl.createTexture();
      this._shadingTexture = this._gl.createTexture();
      this._scratchTexture = this._gl.createTexture();
      this._fb = this._gl.createFramebuffer();

      // create the vertex array and attrib array for the full screenquad
      var verts = [
        // First triangle:
        1.0, 1.0, -1.0, 1.0, -1.0, -1.0,
        // Second triangle:
        -1.0, -1.0, 1.0, -1.0, 1.0, 1.0,
      ];
      this._screenQuadVBO = this._gl.createBuffer();
      this._gl.bindBuffer(this._gl.ARRAY_BUFFER, this._screenQuadVBO);
      this._gl.bufferData(this._gl.ARRAY_BUFFER, new Float32Array(verts), this._gl.STATIC_DRAW);
    }

    // Do not reacquire successful programs: buildProgram increments their reference counts.
    if (!this._screenshader) {
      var screenshader = this._antialias ? ShaderLib.screenaa : ShaderLib.screen;
      this._screenshader = this.buildProgram(
        screenshader.fragmentShader,
        screenshader.vertexShader,
        screenshader.uniforms,
        {}
      );
      if (this._screenshader) {
        this._vertexattribpos = this._gl.getAttribLocation(this._screenshader, "vertexPosition");
      }
    }

    if (!this._AOshader) {
      let aoshader = ShaderLib.ssao;
      this._AOshader = this.buildProgram(
        aoshader.fragmentShader,
        aoshader.vertexShader,
        aoshader.uniforms,
        {}
      );
      if (this._AOshader) {
        this._aovertexattribpos = this._gl.getAttribLocation(this._AOshader, "vertexPosition");
      }
    }

    if (!this._blurshader) {
      let bshader = ShaderLib.blur;
      this._blurshader = this.buildProgram(
        bshader.fragmentShader,
        bshader.vertexShader,
        bshader.uniforms,
        {}
      );
      if (this._blurshader) {
        this._blurvertexattribpos = this._gl.getAttribLocation(this._blurshader, "vertexPosition");
      }
    }
  }

  renderFrameBuffertoScreen() {
    if (this._disposed) return;
    // only needed/works with webgl2
    if (this.isWebGL1() || this._fb === null || !this._screenshader) return;

    this.setViewport(); //draw texture in correct viewport

    // bind default framebuffer
    this._gl.bindFramebuffer(this._gl.FRAMEBUFFER, null);
    this._gl.clear(this._gl.COLOR_BUFFER_BIT | this._gl.DEPTH_BUFFER_BIT);
    this._gl.frontFace(this._gl.CCW);
    this._gl.cullFace(this._gl.BACK);

    // set screen shader and use it
    this._gl.useProgram(this._screenshader);
    this._currentProgram = this._screenshader;
    // disable depth test
    this.setDepthTest(-1);
    this.setDepthWrite(-1);

    // bind vertexarray buffer and texture
    this._gl.bindBuffer(this._gl.ARRAY_BUFFER, this._screenQuadVBO);
    this._gl.enableVertexAttribArray(this._vertexattribpos);
    this._gl.vertexAttribPointer(this._vertexattribpos, 2, this._gl.FLOAT, false, 0, 0);

    this._gl.activeTexture(this._gl.TEXTURE0);
    this._gl.bindTexture(this._gl.TEXTURE_2D, this._targetTexture);

    // Draw 6 vertexes => 2 triangles:
    this._gl.drawArrays(this._gl.TRIANGLES, 0, 6);
  }

  initWebGLObjects(scene) {
    if (!scene.__webglObjects) {
      scene.__webglObjects = [];
      scene.__webglObjectsImmediate = [];
      scene.__webglSprites = [];
      scene.__webglFlares = [];
    }

    // Add objects; this sets up buffers for each geometryGroup
    if (scene.__objectsAdded.length) {
      while (scene.__objectsAdded.length) {
        this.addObject(scene.__objectsAdded[0], scene);
        scene.__objectsAdded.splice(0, 1);
      }

      // Force buffer update during render
      // Hackish fix for initial cartoon-render-then-transparent-surface
      // bug
      this._currentGeometryGroupHash = -1;
    }

    while (scene.__objectsRemoved.length) {
      this.removeObject(scene.__objectsRemoved[0], scene);
      scene.__objectsRemoved.splice(0, 1);
    }

    // update must be called after objects adding / removal
    // This sends typed arrays to GL buffers for each geometryGroup
    for (var o = 0, ol = scene.__webglObjects.length; o < ol; o++) {
      const object = scene.__webglObjects[o].object;
      // A shared geometry can be disposed while another object still uses it.
      if (!object.geometry.__webglInit) this.addObject(object, scene);
      this.updateObject(object);
    }
  }

  getYRatio() {
    if (this.rows !== undefined && this.row !== undefined) return this.rows;
    return 1;
  }

  getXRatio() {
    if (this.cols !== undefined && this.col !== undefined) return this.cols;
    return 1;
  }

  getAspect(width, height) {
    if (width == undefined || height == undefined) {
      width = this._canvas.width;
      height = this._canvas.height;
    }
    var aspect = width / height;
    if (
      this.rows != undefined &&
      this.cols != undefined &&
      this.row != undefined &&
      this.col != undefined
    ) {
      var wid = width / this.cols;
      var hei = height / this.rows;
      aspect = wid / hei;
    }
    return aspect;
  }

  setTexture(texture, slot, is3D) {
    if (this._disposed) return;
    if (texture.needsUpdate) {
      if (!texture.__webglInit) {
        texture.__webglInit = true;
        texture.addEventListener("dispose", this.onTextureDispose);
        (this._textures ||= new Set()).add(texture);
        texture.__webglTexture = this._gl.createTexture();
        this.info.memory.textures++;
      }

      this._gl.activeTexture(this._gl.TEXTURE0 + slot);
      var gltextureType = is3D ? (this._gl as WebGL2RenderingContext).TEXTURE_3D : this._gl.TEXTURE_2D;
      this._gl.bindTexture(gltextureType, texture.__webglTexture);
      this._gl.pixelStorei(this._gl.UNPACK_FLIP_Y_WEBGL, texture.flipY);
      this._gl.pixelStorei(
        this._gl.UNPACK_PREMULTIPLY_ALPHA_WEBGL,
        texture.premultiplyAlpha
      );
      this._gl.pixelStorei(this._gl.UNPACK_ALIGNMENT, texture.unpackAlignment);
      this._gl.pixelStorei(this._gl.PACK_ALIGNMENT, texture.unpackAlignment);

      var glFormat = this.paramToGL(texture.format),
        glType = this.paramToGL(texture.type);

      if (!is3D) {
        var image = texture.image;
        var width = image.width; //might not be defined
        var height = image.height;
        if (typeof width === "undefined") {
          //if no width,
          width = image.length;
          if (glFormat == this._gl.RGBA) {
            width /= 4; //each element takes up 4 bytes
          }
          height = 1;
        }
        this.setTextureParameters(this._gl.TEXTURE_2D, texture);
        if (!this.isWebGL1()) {
          //webgl2
          this._gl.texImage2D(
            this._gl.TEXTURE_2D,
            0,
            glFormat,
            width,
            height,
            0,
            glFormat,
            glType,
            texture.image
          );
        } else {
          this._gl.texImage2D(
            this._gl.TEXTURE_2D,
            0,
            glFormat,
            glFormat,
            glType,
            texture.image
          );
        }
      } else {
        //3D
        this.setTextureParameters((this._gl as WebGL2RenderingContext).TEXTURE_3D, texture);
        (this._gl as WebGL2RenderingContext).texImage3D(
          (this._gl as WebGL2RenderingContext).TEXTURE_3D,
          0,
          (this._gl as WebGL2RenderingContext).R32F,
          texture.image.size.z,
          texture.image.size.y,
          texture.image.size.x,
          0,
          (this._gl as WebGL2RenderingContext).RED,
          this._gl.FLOAT,
          texture.image.data
        );
      }

      texture.needsUpdate = false;

      if (texture.onUpdate) texture.onUpdate();
    } else {
      this._gl.activeTexture(this._gl.TEXTURE0 + slot);
      if (is3D) this._gl.bindTexture((this._gl as WebGL2RenderingContext).TEXTURE_3D, texture.__webglTexture);
      else this._gl.bindTexture(this._gl.TEXTURE_2D, texture.__webglTexture);
    }
  }

  supportsVolumetric() {
    return !this.isWebGL1();
  }

  private enableAttribute(attribute) {
    if (!this._enabledAttributes[attribute]) {
      this._gl.enableVertexAttribArray(attribute);
      this._enabledAttributes[attribute] = true;
    }
  }

  private disableAttributes() {
    for (let attribute in this._enabledAttributes) {
      if (this._enabledAttributes[attribute]) {
        this._gl.disableVertexAttribArray(attribute as any);
        this._enabledAttributes[attribute] = false;
      }
    }
  }

  private setPolygonOffset(polygonOffset, offsetFactor, offsetUnits) {
    if (this._oldPolygonOffset !== polygonOffset) {
      if (polygonOffset) this._gl.enable(this._gl.POLYGON_OFFSET_FILL);
      else this._gl.disable(this._gl.POLYGON_OFFSET_FILL);
    }
  }

  private setLineWidth(width: number) {
    if (width !== this._oldLineWidth) {
      this._gl.lineWidth(width);
      this._oldLineWidth = width;
    }
  }

  private deallocateGeometry(geometry) {
    geometry.__webglInit = undefined;
    const bufferNames = [
      "__webglVertexBuffer", "__webglColorBuffer", "__webglAlphaBuffer",
      "__webglNormalBuffer", "__webglFaceBuffer", "__webglLineBuffer",
      "__webglOffsetBuffer", "__webglRadiusBuffer",
    ];
    const releaseBuffers = (buffers) => {
      let allocated = false;
      for (const name of bufferNames) {
        if (buffers[name] !== undefined) {
          this._gl.deleteBuffer(buffers[name]);
          delete buffers[name];
          allocated = true;
        }
      }
      // createMeshBuffers/createLineBuffers count each allocated group once.
      if (allocated) this.info.memory.geometries--;
    };
    releaseBuffers(geometry);
    for (const group of geometry.geometryGroups || []) releaseBuffers(group);
    this._currentGeometryGroupHash = null;
  }

  private deallocateMaterial(material) {
    var program = material.program;

    if (program === undefined) return;

    material.program = undefined;
    if (this._currentMaterialId === material.id) this._currentMaterialId = -1;

    // only deallocate GL program if this was the last use of shared program
    // assumed there is only single copy of any program in the _programs
    // list
    // (that's how it's constructed)

    var i, il, programInfo;
    var deleteProgram = false;

    for (i = 0, il = this._programs.length; i < il; i++) {
      programInfo = this._programs[i];

      if (programInfo.program === program) {
        programInfo.usedTimes--;

        if (programInfo.usedTimes === 0) {
          deleteProgram = true;
        }

        break;
      }
    }

    if (deleteProgram === true) {
      // avoid using array.splice, this is costlier than creating new
      // array from scratch

      var newPrograms = [];

      for (i = 0, il = this._programs.length; i < il; i++) {
        programInfo = this._programs[i];

        if (programInfo.program !== program) {
          newPrograms.push(programInfo);
        }
      }

      this._programs = newPrograms;

      this._gl.deleteProgram(program);
      if (this._currentProgram === program) {
        this._currentProgram = null;
        this._currentGeometryGroupHash = null;
      }

      this.info.memory.programs--;
    }
  }

  private deallocateTexture(texture) {
    if (texture.image && texture.image.__webglTextureCube) {
      this._gl.deleteTexture(texture.image.__webglTextureCube);
      delete texture.image.__webglTextureCube;
    } else {
      if (!texture.__webglInit) return;
      this._gl.deleteTexture(texture.__webglTexture);
    }
    texture.__webglInit = false;
    delete texture.__webglTexture;
    texture.needsUpdate = true;
    this.info.memory.textures--;
  }

  private readonly onGeometryDispose = (event) => {
    var geometry = event.target;
    geometry.removeEventListener("dispose", this.onGeometryDispose);
    this._geometries?.delete(geometry);
    this.deallocateGeometry(geometry);
  };

  private readonly onTextureDispose = (event) => {
    var texture = event.target;
    texture.removeEventListener("dispose", this.onTextureDispose);
    this._textures?.delete(texture);
    this.deallocateTexture(texture);
  };

  private readonly onMaterialDispose = (event) => {
    var material = event.target;
    material.removeEventListener("dispose", this.onMaterialDispose);
    this._materials?.delete(material);
    this.deallocateMaterial(material);
    material.needsUpdate = true;
  };

  // Compile and return shader
  private getShader(type, str) {
    var shader;

    if (!this.isWebGL1() && !str.startsWith("#version")) {
      //convert webgl1 to webgl2, unless a version is already explicit
      str = str.replace(/gl_FragDepthEXT/g, "gl_FragDepth");
      if (type == "fragment") {
        str = str.replace(/varying/g, "in");
      } else {
        str = str.replace(/varying/g, "out");
      }
      str = str.replace(/attribute/g, "in");
      str = str.replace(/texture2D/g, "texture");
      str = str.replace(/\/\/DEFINEFRAGCOLOR/g, "out vec4 glFragColor;");
      str = str.replace(/gl_FragColor/g, "glFragColor");
      str = "#version 300 es\n" + str;
    }
    if (type === "fragment") shader = this._gl.createShader(this._gl.FRAGMENT_SHADER);
    else if (type === "vertex") shader = this._gl.createShader(this._gl.VERTEX_SHADER);

    if (shader == null) {
      console.error("Could not create " + type + " shader");
      return null;
    }

    this._gl.shaderSource(shader, str);
    this._gl.compileShader(shader);

    if (!this._gl.getShaderParameter(shader, this._gl.COMPILE_STATUS)) {
      console.error(this._gl.getShaderInfoLog(shader));
      console.error("could not initialize shader");
      this._gl.deleteShader(shader);
      return null;
    }

    return shader;
  }

  // Compile appropriate shaders (if necessary) from source code and attach to
  // gl program.
  private buildProgram(fragmentShader, vertexShader, uniforms, parameters) {
    if (this._disposed) return null;
    var p, pl, program, code;
    var chunks = [];

    chunks.push(fragmentShader);
    chunks.push(vertexShader);

    for (p in parameters) {
      chunks.push(p);
      chunks.push(parameters[p]);
    }

    code = chunks.join();

    // check if program has already been compiled

    for (p = 0, pl = this._programs.length; p < pl; p++) {
      var programInfo = this._programs[p];

      if (programInfo.code === code) {
        programInfo.usedTimes++;

        return programInfo.program;
      }
    }

    // check if program requires webgl2
    if (this.isWebGL1()) {
      if (parameters.volumetric)
        throw new Error(
          "Volumetric rendering requires webgl2 which is not supported by your hardware."
        );
    }

    // Set up new program and compile shaders
    program = this._gl.createProgram();
    if (program == null) {
      console.error("Could not create shader program");
      return null;
    }

    // set up precision
    var precision = this._precision;
    var prefix = "precision " + precision + " float;";

    var prefix_vertex = [
      parameters.volumetric ? "#version 300 es" : "",
      prefix,
    ].join("\n");

    var prefix_fragment = [
      parameters.volumetric ? "#version 300 es" : "",
      parameters.fragdepth && this.isWebGL1()
        ? "#extension GL_EXT_frag_depth: enable"
        : "",
      parameters.shaded ? "#define SHADED 1" : "",
      parameters.wireframe ? "#define WIREFRAME 1" : "",
      prefix,
    ].join("\n");

    var glFragmentShader = this.getShader(
      "fragment",
      prefix_fragment + fragmentShader
    );
    var glVertexShader = this.getShader("vertex", prefix_vertex + vertexShader);

    if (!glVertexShader || !glFragmentShader) {
      if (glVertexShader) this._gl.deleteShader(glVertexShader);
      if (glFragmentShader) this._gl.deleteShader(glFragmentShader);
      this._gl.deleteProgram(program);
      return null;
    }

    this._gl.attachShader(program, glVertexShader);
    this._gl.attachShader(program, glFragmentShader);

    this._gl.linkProgram(program);
    // The linked program retains its executable without the shader objects.
    this._gl.detachShader(program, glVertexShader);
    this._gl.deleteShader(glVertexShader);
    this._gl.detachShader(program, glFragmentShader);
    this._gl.deleteShader(glFragmentShader);

    if (!this._gl.getProgramParameter(program, this._gl.LINK_STATUS)) {
      console.error("Could not link shader program: " + this._gl.getProgramInfoLog(program));
      this._gl.deleteProgram(program);
      return null;
    }

    // gather and cache uniform variables and attributes

    program.uniforms = {};
    program.attributes = {};

    var identifiers, u, i;

    // uniform vars
    identifiers = [
      "viewMatrix",
      "modelViewMatrix",
      "projectionMatrix",
      "normalMatrix",
      "vWidth",
      "vHeight"
    ];

    // custom uniform vars
    for (u in uniforms) identifiers.push(u);

    for (i = 0; i < identifiers.length; i++) {
      var uniformVar = identifiers[i];
      program.uniforms[uniformVar] = this._gl.getUniformLocation(
        program,
        uniformVar
      );
    }

    // attributes
    identifiers = [
      "position",
      "normal",
      "color",
      "lineDistance",
      "offset",
      "radius",
      "alpha",
    ];

    for (i = 0; i < identifiers.length; i++) {
      var attributeVar = identifiers[i];
      program.attributes[attributeVar] = this._gl.getAttribLocation(
        program,
        attributeVar
      );
    }

    program.id = this._programs_counter++;
    this._programs.push({
      program: program,
      code: code,
      usedTimes: 1,
    });
    this.info.memory.programs = this._programs.length;

    return program;
  }

  private setProgram(camera, lights, fog, material, object) {
    if (material.needsUpdate) {
      if (material.program) this.deallocateMaterial(material);

      this.initMaterial(material, lights, fog, object);
      material.needsUpdate = false;
    }
    if (material.program == null) return null;

    var refreshMaterial = false;

    // p_uniforms: uniformVarName => uniformLocation
    // m_uniforms: uniformVarName => uniformJsVal
    var program = material.program,
      p_uniforms = program.uniforms,
      m_uniforms = material.uniforms;

    if (program != this._currentProgram) {
      this._gl.useProgram(program);
      this._currentProgram = program;

      refreshMaterial = true;
    }

    if (material.id != this._currentMaterialId) {
      this._currentMaterialId = material.id;
      refreshMaterial = true;
    }

    if (camera != this._currentCamera) {
      this._currentCamera = camera;
      refreshMaterial = true;
    }

    if (p_uniforms.projectionMatrix) {
      this._gl.uniformMatrix4fv(
        p_uniforms.projectionMatrix,
        false,
        camera.projectionMatrix.elements
      );
    }

    if (p_uniforms.modelViewMatrix) {
      this._gl.uniformMatrix4fv(
        p_uniforms.modelViewMatrix,
        false,
        object._modelViewMatrix.elements
      );
    }

    if (p_uniforms.normalMatrix) {
      this._gl.uniformMatrix3fv(
        p_uniforms.normalMatrix,
        false,
        object._normalMatrix.elements
      );
    }

    if (p_uniforms.projinv) {
      this._projInverse.getInverse(camera.projectionMatrix);
      this._gl.uniformMatrix4fv(p_uniforms.projinv, false, this._projInverse.elements);
    }

    if (p_uniforms.viewMatrix) {
      this._gl.uniformMatrix4fv(
        p_uniforms.viewMatrix,
        false,
        camera.matrixWorldInverse.elements
      );
    }

    if (p_uniforms.vWidth) {
      this._gl.uniform1f(p_uniforms.vWidth, this._viewportWidth);
    }
    if (p_uniforms.vHeight) {
      this._gl.uniform1f(p_uniforms.vHeight, this._viewportHeight);
    }
    // Send projection matrix to uniform variable in shader
    if (refreshMaterial) {
      // Load projection, model-view matrices for perspective

      // Set up correct fog uniform vals
      m_uniforms.fogColor.value = fog.color;
      m_uniforms.fogNear.value = fog.near;
      m_uniforms.fogFar.value = fog.far;

      // Set up lights for lambert shader
      if (
        material.shaderID.startsWith("lambert") ||
        material.shaderID === "instanced" ||
        material.shaderID.endsWith("imposter")
      ) {
        // load view and normal matrices for directional and object
        // lighting

        if (this._lightsNeedUpdate) {
          this.setupLights(lights);
          this._lightsNeedUpdate = false;
        }

        // Set up correct light uniform var vals
        m_uniforms.directionalLightColor.value = this._lights.directional.colors;
        m_uniforms.directionalLightDirection.value =
          this._lights.directional.positions;
      } else if (material.shaderID.endsWith("outline")) {
        m_uniforms.outlineColor.value = material.outlineColor;
        m_uniforms.outlineWidth.value = material.outlineWidth;
        m_uniforms.outlinePushback.value = material.outlinePushback;
        m_uniforms.outlineMaxPixels.value = material.outlineMaxPixels * this.devicePixelRatio;
      } else if (material.shaderID === "volumetric") {
        //need a matrix that maps back from model coordinates to texture coordinates
        //  textureMat*modelInv*position
        object._modelViewMatrix.getScale(this._direction); //scale factor of conversion
        this._worldInverse.getInverse(object._modelViewMatrix);
        this._projInverse.getInverse(camera.projectionMatrix);
        this._textureMatrix.multiplyMatrices(
          object.material.texmatrix,
          this._worldInverse
        );
        this._gl.uniformMatrix4fv(
          p_uniforms.textmat,
          false,
          this._textureMatrix.elements
        );
        this._gl.uniformMatrix4fv(p_uniforms.projinv, false, this._projInverse.elements);

        //  need the resolution (step size of ray in viewer coordinates)
        let invscale = Math.min(
          Math.min(this._direction.x, this._direction.y),
          this._direction.z
        );
        m_uniforms.step.value = object.material.unit * invscale;
        m_uniforms.maxdepth.value = object.material.maxdepth * invscale;
        m_uniforms.transfermax.value = object.material.transfermax;
        m_uniforms.transfermin.value = object.material.transfermin;
        m_uniforms.subsamples.value = object.material.subsamples;

        this.setTexture(object.material.transferfn, 4, false);
        this.setTexture(object.material.map, 3, true);
        //depth texture from the renderbuffer, for volumetric integration with surfaces
        this._gl.activeTexture(this._gl.TEXTURE5);
        this._gl.bindTexture(this._gl.TEXTURE_2D, this._depthTexture);
      }

      // opacity, diffuse, emissive, etc
      m_uniforms.opacity.value = material.opacity;
      if (m_uniforms.alphaCut) m_uniforms.alphaCut.value = material.alphaCut || 0;
      if (m_uniforms.alphaMax) m_uniforms.alphaMax.value = material.alphaMax ?? 2.0;

      // Load any other material specific uniform variables to gl shaders
      this.loadMaterialUniforms(p_uniforms, m_uniforms);
    }

    if (m_uniforms.shading) {
      if (m_uniforms.shading.value == 3) {
        this._gl.activeTexture(this._gl.TEXTURE0 + this.SHADE_TEXTURE);
        this._gl.bindTexture(this._gl.TEXTURE_2D, this._shadingTexture);
      } else {
        console.error("Invalid shading textures.");
      }
    }

    return program;
  }

  private loadMaterialUniforms(p_uniforms, m_uniforms) {
    var uniformVar, type, uniformVal, uniformLoc;

    for (uniformVar in m_uniforms) {
      if (!p_uniforms[uniformVar]) continue;

      type = m_uniforms[uniformVar].type;
      uniformVal = m_uniforms[uniformVar].value;
      uniformLoc = p_uniforms[uniformVar];

      // single float
      if (type === "f") this._gl.uniform1f(uniformLoc, uniformVal);
      // single integer
      else if (type === "i") this._gl.uniform1i(uniformLoc, uniformVal);
      // array of floats
      else if (type === "fv") this._gl.uniform3fv(uniformLoc, uniformVal);
      // color - r,g,b floats
      else if (type === "c")
        this._gl.uniform3f(uniformLoc, uniformVal.r, uniformVal.g, uniformVal.b);
      else if (type === "f4")
        this._gl.uniform4f(
          uniformLoc,
          uniformVal[0],
          uniformVal[1],
          uniformVal[2],
          uniformVal[3]
        );
    }
  }

  // Objects adding

  private addObject(object, scene) {
    if (this._disposed) return;
    var g, gl, geometry, geometryGroup;

    if (!object.__webglInit || (object.geometry && !object.geometry.__webglInit)) {
      object.__webglInit = true;

      object._modelViewMatrix = new Matrix4();
      object._normalMatrix = new Matrix3();

      if (
        object.geometry !== undefined &&
        object.geometry.__webglInit === undefined
      ) {
        object.geometry.__webglInit = true;
        object.geometry.addEventListener("dispose", this.onGeometryDispose);
        (this._geometries ||= new Set()).add(object.geometry);
      }

      if (object instanceof Mesh || object instanceof Line) {
        geometry = object.geometry;

        for (g = 0, gl = geometry.geometryGroups.length; g < gl; g++) {
          geometryGroup = geometry.geometryGroups[g];

          geometryGroup.id = this._geometryGroupCounter++;

          // initialise VBO on the first access

          if (!geometryGroup.__webglVertexBuffer) {
            if (object instanceof Mesh) {
              this.createMeshBuffers(geometryGroup);
              geometry.elementsNeedUpdate = true;
              geometry.normalsNeedUpdate = true;
            } else if (object instanceof Line) this.createLineBuffers(geometryGroup);

            geometry.verticesNeedUpdate = true;
            geometry.colorsNeedUpdate = true;
          }
        }
      }
    }

    if (!object.__webglActive) {
      if (object instanceof Mesh || object instanceof Line) {
        geometry = object.geometry;

        for (g = 0, gl = geometry.geometryGroups.length; g < gl; g++) {
          geometryGroup = geometry.geometryGroups[g];

          this.addBuffer(scene.__webglObjects, geometryGroup, object);
        }
      }

      // Sprite
      else if (object instanceof Sprite) scene.__webglSprites.push(object);

      object.__webglActive = true;
    }
  }

  private updateObject(object) {
    var geometry = object.geometry,
      geometryGroup;

    if (object instanceof Mesh || object instanceof Line) {
      // Each group has a render record, but the first update uploads all dirty groups.
      // Avoid rescanning them for every subsequent record, or for an unchanged view.
      if (!geometry.verticesNeedUpdate && !geometry.elementsNeedUpdate &&
          !geometry.colorsNeedUpdate && !geometry.normalsNeedUpdate &&
          !geometry.alphasNeedUpdate && !geometry.colorsOnlyNeedUpdate) {
        geometry.buffersNeedUpdate = false;
        return;
      }

      // Animation fast path: when only positions (syncAtomPositions, syncSphereRadii), per-vertex
      // alpha (syncAtomOpacities) and/or per-vertex color (syncAtomColors) moved, respecify just those buffers rather than
      // reallocating every array in the group. Colors or elements going dirty (or a group whose
      // buffers don't exist yet) falls back to the full upload -- which is also what happens on
      // the first build, since initGeometryBuffers marks colors dirty alongside vertices.
      var partialUpload =
        (geometry.verticesNeedUpdate || geometry.normalsNeedUpdate || geometry.alphasNeedUpdate ||
          geometry.colorsOnlyNeedUpdate) &&
        !geometry.elementsNeedUpdate &&
        !geometry.colorsNeedUpdate;

      for (var g = 0, gl = geometry.geometryGroups.length; g < gl; g++) {
        geometryGroup = geometry.geometryGroups[g];

        if (partialUpload) {
          var wrote = true;
          if (geometry.verticesNeedUpdate || geometry.normalsNeedUpdate)
            wrote = this.setPositionBuffersOnly(geometryGroup, geometry.verticesNeedUpdate, geometry.normalsNeedUpdate);
          if (wrote && geometry.alphasNeedUpdate)
            wrote = this.setAlphaBufferOnly(geometryGroup);
          if (wrote && geometry.colorsOnlyNeedUpdate)
            wrote = this.setColorBufferOnly(geometryGroup);
          if (!wrote) {
            this.setBuffers(geometryGroup, this._gl.STATIC_DRAW);
          }
        } else if (
          geometry.verticesNeedUpdate ||
          geometry.elementsNeedUpdate ||
          geometry.colorsNeedUpdate ||
          geometry.normalsNeedUpdate ||
          geometry.alphasNeedUpdate ||
          geometry.colorsOnlyNeedUpdate
        ) {
          this.setBuffers(geometryGroup, this._gl.STATIC_DRAW);
        }
      }

      geometry.verticesNeedUpdate = false;
      geometry.elementsNeedUpdate = false;
      geometry.normalsNeedUpdate = false;
      geometry.alphasNeedUpdate = false;
      geometry.colorsOnlyNeedUpdate = false;
      geometry.colorsNeedUpdate = false;

      geometry.buffersNeedUpdate = false;
    }
  }

  private removeObject(object, scene) {
    if (object instanceof Mesh || object instanceof Line)
      this.removeInstances(scene.__webglObjects, object);
    else if (object instanceof Sprite)
      this.removeInstancesDirect(scene.__webglSprites, object);

    object.__webglActive = false;
  }

  // Scratch for sortAlphaQuads, reused across frames so the per-frame sort allocates nothing.
  private _sortKeys: Float32Array | null = null;
  private _sortOrder: number[] = [];

  // Back-to-front quad sort for per-vertex-alpha imposter geometry (issue #166).
  // Rewrites the group's faceArray in place: quad q's indices are always [4q,4q+1,4q+2,
  // 4q+2,4q+3,4q] (see GLModel.drawSphereImposter), so regenerating the six-index groups in
  // sorted order is idempotent and never touches the vertex data.
  private sortAlphaQuads(geometryGroup, object) {
    const nQuads = (geometryGroup.vertices / 4) | 0;
    if (nQuads < 2 || !geometryGroup.vertexArray) return;
    const va = geometryGroup.vertexArray;
    // a stick quad holds one end in its vertices and the other in its normals: its key is the
    // middle of the two, so a half-stick sorts the same whichever end it was written from
    const na = object.material?.shaderID === "stickimposter" ? geometryGroup.normalArray : null;
    const fa = geometryGroup.faceArray;
    const m = object._modelViewMatrix.elements;
    if (!this._sortKeys || this._sortKeys.length < nQuads) {
      this._sortKeys = new Float32Array(nQuads);
    }
    const keys = this._sortKeys, order = this._sortOrder;
    order.length = nQuads;
    for (let q = 0; q < nQuads; q++) {
      const o = q * 12; // the quad's first vertex IS the atom center (all four are)
      let x = va[o], y = va[o + 1], z = va[o + 2];
      if (na) { x = (x + na[o]) / 2; y = (y + na[o + 1]) / 2; z = (z + na[o + 2]) / 2; }
      keys[q] = m[2] * x + m[6] * y + m[10] * z + m[14];
      order[q] = q;
    }
    // The camera looks down -z in view space: most negative z = farthest = drawn first.
    order.sort((a, b) => keys[a] - keys[b]);
    for (let p = 0; p < nQuads; p++) {
      const v = order[p] * 4, f = p * 6;
      fa[f] = v; fa[f + 1] = v + 1; fa[f + 2] = v + 2;
      fa[f + 3] = v + 2; fa[f + 4] = v + 3; fa[f + 5] = v;
    }
  }

  private removeInstances(objList, object) {
    for (var o = objList.length - 1; o >= 0; --o) {
      if (objList[o].object === object) {
        this.releaseBufferMaterials(objList[o]);
        objList.splice(o, 1);
      }
    }
  }

  private removeInstancesDirect(objList, object) {
    for (var o = objList.length - 1; o >= 0; --o) {
      if (objList[o] === object) objList.splice(o, 1);
    }
  }

  private releaseBufferMaterials(globject) {
    // Only these pass materials are renderer-owned; the base material and its
    // textures remain owned by the scene object. Deferred retirement lets the
    // replacement passes reuse their programs during this render.
    if (globject.opaqueDepth || globject.transparentDepth || globject.opaqueShaded) {
      disposeMaterials([globject.opaqueDepth, globject.transparentDepth, globject.opaqueShaded].filter(Boolean));
    }
    globject.opaqueDepth = null;
    globject.transparentDepth = null;
    globject.opaqueShaded = null;
    globject.hasAO = false;
  }

  private unrollBufferMaterial(globject) {
    this.releaseBufferMaterials(globject);
    var object = globject.object;
    var material = object.material;

    if (material.volumetric) {
      globject.opaque = null;
      globject.transparent = null;
      globject.volumetric = material;
    } else if (material.transparent) {
      globject.opaque = null;
      globject.volumetric = null;
      globject.transparent = material;
      // SORTED TRANSLUCENT PATH (issue #166): geometry carrying per-vertex alpha skips the
      // depth-prime. The prime elects one translucent layer per pixel -- correct for a
      // translucent SURFACE, but per-atom translucency needs LAYERS to accumulate, so these
      // meshes get back-to-front quad sorting in renderBuffer instead (see sortAlphaQuads).
      if (!material.wireframe && !object.geometry?.alpha) {
        let blankMaterial = material.clone();
        blankMaterial.opacity = 0.0;
        globject.transparentDepth = blankMaterial;
      } else if (!material.wireframe && ALPHA_PRIMED_SHADERS.has(material.shaderID)) {
        // NEARLY SOLID ATOMS DRAW FIRST (issue #166): the quad sort orders one geometry group,
        // and nothing orders one mesh against another. With no depth written, a mesh drawn
        // later painted over whatever was drawn before it: a nearly solid atom came out on top
        // of a fainter atom in front of it that belonged to an earlier mesh (another model, or
        // the half-sticks against the spheres). So the atoms at ALPHA_DEPTH_CUT or more are
        // drawn here instead, in the pass that runs over every mesh before anything
        // translucent, with colour and depth; the translucent pass then skips them (alphaMax)
        // and blends the fainter atoms over them, depth-tested. The imposter shaders make the
        // split per fragment, by the atom's alpha.
        let nearSolid: any = material.clone();
        nearSolid.depthWrite = true;
        nearSolid.alphaCut = ALPHA_DEPTH_CUT;
        nearSolid.alphaMax = 2.0;
        material.alphaMax = ALPHA_DEPTH_CUT;
        globject.transparentDepth = nearSolid;
      }
    } else {
      globject.opaque = material;
      globject.transparent = null;
      globject.volumetric = null;
      if (material.hasAO) {
        globject.hasAO = true;
      }
      if (this._AOEnabled || globject.hasAO) {
        globject.opaqueShaded = material.clone();
        globject.opaqueShaded.shaded = true;
      }

    }
  }

  // Coordinate-only update: respecify just the position data in the buffers that already hold
  // it, leaving color/radius/alpha/face buffers untouched. Valid because the animation path
  // (GLModel.syncAtomPositions) never changes vertex COUNT -- the arrays were truncated to
  // their final length by initTypedArrays before the first upload -- so the byte length here
  // always matches what bufferData originally allocated.
  //
  // Normals count as position data here: a stick imposter stores its far endpoint in the normal
  // array, so animating a bond dirties normals as well as vertices.
  private setPositionBuffersOnly(geometryGroup, doVertices: boolean, doNormals: boolean): boolean {
    var wrote = false;

    if (doVertices && geometryGroup.vertexArray) {
      var buffer =
        geometryGroup.__webglOffsetBuffer !== undefined
          ? geometryGroup.__webglOffsetBuffer
          : geometryGroup.__webglVertexBuffer;
      if (buffer === undefined || buffer === null) return false;
      this._gl.bindBuffer(this._gl.ARRAY_BUFFER, buffer);
      this._gl.bufferSubData(this._gl.ARRAY_BUFFER, 0, geometryGroup.vertexArray);
      wrote = true;
    }

    if (doNormals && geometryGroup.normalArray) {
      if (geometryGroup.__webglNormalBuffer === undefined || geometryGroup.__webglNormalBuffer === null) return false;
      this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglNormalBuffer);
      this._gl.bufferSubData(this._gl.ARRAY_BUFFER, 0, geometryGroup.normalArray);
      wrote = true;
    }

    return wrote;
  }

  // Opacity-only update (GLModel.syncAtomOpacities): respecify the per-vertex alpha buffer and
  // nothing else. Same length guarantee as setPositionBuffersOnly -- opacity changes never add
  // or remove vertices -- so bufferSubData fits the allocation bufferData made.
  private setAlphaBufferOnly(geometryGroup): boolean {
    if (!geometryGroup.alphaArray) return false;
    if (geometryGroup.__webglAlphaBuffer === undefined || geometryGroup.__webglAlphaBuffer === null) return false;
    this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglAlphaBuffer);
    this._gl.bufferSubData(this._gl.ARRAY_BUFFER, 0, geometryGroup.alphaArray);
    return true;
  }

  // Color-only update (GLModel.syncAtomColors): respecify the per-vertex color buffer and
  // nothing else. The same length guarantee: a color change never adds or removes vertices.
  private setColorBufferOnly(geometryGroup): boolean {
    if (!geometryGroup.colorArray) return false;
    if (geometryGroup.__webglColorBuffer === undefined || geometryGroup.__webglColorBuffer === null) return false;
    this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglColorBuffer);
    this._gl.bufferSubData(this._gl.ARRAY_BUFFER, 0, geometryGroup.colorArray);
    return true;
  }

  private setBuffers(geometryGroup, hint) {
    var vertexArray = geometryGroup.vertexArray;
    var colorArray = geometryGroup.colorArray;

    // Instanced geometry uploads positions to the offset buffer.
    this._gl.bindBuffer(this._gl.ARRAY_BUFFER,
      geometryGroup.__webglOffsetBuffer !== undefined
        ? geometryGroup.__webglOffsetBuffer
        : geometryGroup.__webglVertexBuffer);
    this._gl.bufferData(this._gl.ARRAY_BUFFER, vertexArray, hint);
    // color buffers
    this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglColorBuffer);
    this._gl.bufferData(this._gl.ARRAY_BUFFER, colorArray, hint);

    // normal buffers
    if (
      geometryGroup.normalArray &&
      geometryGroup.__webglNormalBuffer !== undefined
    ) {
      var normalArray = geometryGroup.normalArray;
      this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglNormalBuffer);
      this._gl.bufferData(this._gl.ARRAY_BUFFER, normalArray, hint);
    }

    // radius buffers
    if (
      geometryGroup.radiusArray &&
      geometryGroup.__webglRadiusBuffer !== undefined
    ) {
      this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglRadiusBuffer);
      this._gl.bufferData(this._gl.ARRAY_BUFFER, geometryGroup.radiusArray, hint);
    }

    // per-vertex alpha buffers (issue #166)
    if (
      geometryGroup.alphaArray &&
      geometryGroup.__webglAlphaBuffer !== undefined
    ) {
      this._gl.bindBuffer(this._gl.ARRAY_BUFFER, geometryGroup.__webglAlphaBuffer);
      this._gl.bufferData(this._gl.ARRAY_BUFFER, geometryGroup.alphaArray, hint);
    }

    // face (index) buffers
    if (
      geometryGroup.faceArray &&
      geometryGroup.__webglFaceBuffer !== undefined
    ) {
      var faceArray = geometryGroup.faceArray;
      this._gl.bindBuffer(this._gl.ELEMENT_ARRAY_BUFFER, geometryGroup.__webglFaceBuffer);
      this._gl.bufferData(this._gl.ELEMENT_ARRAY_BUFFER, faceArray, hint);
    }

    // line (index) buffers (for wireframe)
    if (
      geometryGroup.lineArray &&
      geometryGroup.__webglLineBuffer !== undefined
    ) {
      var lineArray = geometryGroup.lineArray;
      this._gl.bindBuffer(this._gl.ELEMENT_ARRAY_BUFFER, geometryGroup.__webglLineBuffer);
      this._gl.bufferData(this._gl.ELEMENT_ARRAY_BUFFER, lineArray, hint);
    }
  }

  // Creates appropriate gl buffers for geometry chunk
  // TODO: do we need line buffer for mesh objects?
  // Also, can we integrate this with createLineBuffers?
  private createMeshBuffers(geometryGroup) {
    if (geometryGroup.radiusArray) {
      geometryGroup.__webglRadiusBuffer = this._gl.createBuffer();
    }
    if (geometryGroup.alphaArray) {
      geometryGroup.__webglAlphaBuffer = this._gl.createBuffer();
    }
    if (geometryGroup.useOffset) {
      geometryGroup.__webglOffsetBuffer = this._gl.createBuffer();
    }
    geometryGroup.__webglVertexBuffer = this._gl.createBuffer();
    geometryGroup.__webglNormalBuffer = this._gl.createBuffer();
    geometryGroup.__webglColorBuffer = this._gl.createBuffer();

    geometryGroup.__webglFaceBuffer = this._gl.createBuffer();
    geometryGroup.__webglLineBuffer = this._gl.createBuffer();

    this.info.memory.geometries++;
  }

  private createLineBuffers(geometry) {
    geometry.__webglVertexBuffer = this._gl.createBuffer();
    geometry.__webglColorBuffer = this._gl.createBuffer();

    this.info.memory.geometries++;
  }

  private addBuffer(objlist, buffer, object) {
    objlist.push({
      buffer: buffer,
      object: object,
      opaque: null,
      transparent: null,
    });
  }

  private setupMatrices(object, camera) {
    object._modelViewMatrix.multiplyMatrices(
      camera.matrixWorldInverse,
      object.matrixWorld
    );

    object._normalMatrix.getInverse(object._modelViewMatrix);
    object._normalMatrix.transpose();
  }

  // Fallback filters for non-power-of-2 textures
  private filterFallback(filter) {
    return this._gl.LINEAR;
  }

  private setTextureParameters(textureType, texture) {
    if (textureType == this._gl.TEXTURE_2D) {
      this._gl.texParameteri(textureType, this._gl.TEXTURE_WRAP_S, this._gl.CLAMP_TO_EDGE);
      this._gl.texParameteri(textureType, this._gl.TEXTURE_WRAP_T, this._gl.CLAMP_TO_EDGE);
      this._gl.texParameteri(
        textureType,
        this._gl.TEXTURE_MAG_FILTER,
        this.filterFallback(texture.magFilter)
      );
      this._gl.texParameteri(
        textureType,
        this._gl.TEXTURE_MIN_FILTER,
        this.filterFallback(texture.minFilter)
      );
    } else {
      // 3Dtexture
      this._gl.texParameteri(textureType, this._gl.TEXTURE_WRAP_S, this._gl.CLAMP_TO_EDGE);
      this._gl.texParameteri(textureType, this._gl.TEXTURE_WRAP_T, this._gl.CLAMP_TO_EDGE);
      this._gl.texParameteri(textureType, (this._gl as WebGL2RenderingContext).TEXTURE_WRAP_R, this._gl.CLAMP_TO_EDGE);

      if (this._extColorBufferFloat && this._extFloatLinear) {
        //linear interpolation isn't supported by default (despite being the default??)
        this._gl.texParameteri(textureType, this._gl.TEXTURE_MAG_FILTER, this._gl.LINEAR);
        this._gl.texParameteri(textureType, this._gl.TEXTURE_MIN_FILTER, this._gl.LINEAR);
      } else {
        this._gl.texParameteri(textureType, this._gl.TEXTURE_MAG_FILTER, this._gl.NEAREST);
        this._gl.texParameteri(textureType, this._gl.TEXTURE_MIN_FILTER, this._gl.NEAREST);
      }
    }
  }

  // Map constants to WebGL constants

  private paramToGL(p) {
    if (p === UnsignedByteType) return this._gl.UNSIGNED_BYTE;
    if (p === RGBAFormat) return this._gl.RGBA;
    if (p === NearestFilter) return this._gl.NEAREST;

    return 0;
  }

  private setupLights(lights) {
    var l,
      ll,
      light,
      color,
      intensity,
      zlights = this._lights,
      dirColors = zlights.directional.colors,
      dirPositions = zlights.directional.positions,
      dirOffset = 0;

    for (l = 0, ll = lights.length; l < ll; l++) {
      light = lights[l];

      color = light.color;
      intensity = light.intensity;

      if (light instanceof Light) {

        this._direction.getPositionFromMatrix(light.matrixWorld);
        this._vector3.getPositionFromMatrix(light.target.matrixWorld);
        this._direction.sub(this._vector3);
        this._direction.normalize();

        if (this._direction.x === 0 && this._direction.y === 0 && this._direction.z === 0)
          continue;

        dirPositions[dirOffset] = this._direction.x;
        dirPositions[dirOffset + 1] = this._direction.y;
        dirPositions[dirOffset + 2] = this._direction.z;

        dirColors[dirOffset] = color.r * intensity;
        dirColors[dirOffset + 1] = color.g * intensity;
        dirColors[dirOffset + 2] = color.b * intensity;

        dirOffset += 3;
      }
    }
  }

  private initGL() {

    try {
      //safari and firefox do not seem to respect alpha in transferFromImageBitmap
      //and so can't use offscreen canvas with grids
      //I tried using drawImage with a 2d canvas and it worked but was noticeably laggy
      if (OffscreenCanvas && !(this.rows != undefined &&
        this.cols != undefined && this.row != undefined &&
        this.col != undefined)) {
        if (_gl_singleton == null || _gl_singleton.isContextLost()) {
          _offscreen_singleton = new OffscreenCanvas(this._canvas.width, this._canvas.height);
          _gl_singleton = _offscreen_singleton.getContext("webgl2", {
            alpha: true,
            premultipliedAlpha: this._premultipliedAlpha,
            antialias: this._antialias,
            preserveDrawingBuffer: this._preserveDrawingBuffer,
          }) as WebGL2RenderingContext;
        }
        this._offscreen = _offscreen_singleton;
        this._gl = _gl_singleton;
        this._bitmap = this._canvas.getContext("bitmaprenderer", {
          alpha: true
        });

      } else {
        if (
          !(this._gl = this._canvas.getContext("webgl2", {
            alpha: this._alpha,
            premultipliedAlpha: this._premultipliedAlpha,
            antialias: this._antialias,
            preserveDrawingBuffer: this._preserveDrawingBuffer,
          }))
        ) {
          if (
            !(this._gl = this._canvas.getContext("experimental-webgl", {
              alpha: this._alpha,
              premultipliedAlpha: this._premultipliedAlpha,
              antialias: this._antialias,
              preserveDrawingBuffer: this._preserveDrawingBuffer,
            }))
          ) {
            if (
              !(this._gl = this._canvas.getContext("webgl", {
                alpha: this._alpha,
                premultipliedAlpha: this._premultipliedAlpha,
                antialias: this._antialias,
                preserveDrawingBuffer: this._preserveDrawingBuffer,
              }))
            ) {
              throw "Error creating WebGL context.";
            }
          }
        }
      }
      var vers = this._gl.getParameter(this._gl.VERSION);
      this._webglversion = parseInt(vers[6]);
    } catch (error) {
      console.error(error);
    }
  }

  private isWebGL1() {
    return this._webglversion == 1;
  }

  private setDefaultGLState() {
    this._gl.clearDepth(1);
    this._gl.clearStencil(0);

    this._gl.enable(this._gl.DEPTH_TEST);
    this._gl.depthFunc(this._gl.LEQUAL);

    this._gl.frontFace(this._gl.CCW);
    this._gl.cullFace(this._gl.BACK);
    this._gl.enable(this._gl.CULL_FACE);

    this._gl.enable(this._gl.BLEND);
    this._gl.blendEquation(this._gl.FUNC_ADD);
    this._gl.blendFunc(this._gl.SRC_ALPHA, this._gl.ONE_MINUS_SRC_ALPHA);

    this._gl.clearColor(this._clearColor.r, this._clearColor.g, this._clearColor.b, this._clearAlpha);
  }

  // rendering
  private renderObjects(
    renderList,
    reverse,
    materialType,
    camera,
    lights,
    fog,
    useBlending
  ) {
    var webglObject, object, buffer, material, start, end, delta;

    // Forward or backward render


    if (reverse) {
      start = renderList.length - 1;
      end = -1;
      delta = -1;
    } else {
      start = 0;
      end = renderList.length;
      delta = 1;
    }

    for (var i = start; i !== end; i += delta) {
      webglObject = renderList[i];

      if (webglObject.render) {
        object = webglObject.object;
        buffer = webglObject.buffer;
        material = webglObject[materialType];

        //convert to AO if needed
        if ((webglObject.hasAO || this._AOEnabled) &&
          this.canRenderAmbientOcclusion() && webglObject[materialType + "Shaded"]) {
          material = webglObject[materialType + "Shaded"];
        }
        if (!material) continue;

        this.setBlending(useBlending);

        this.setDepthTest(material.depthTest);
        this.setDepthWrite(material.depthWrite);
        this.setPolygonOffset(
          material.polygonOffset,
          material.polygonOffsetFactor,
          material.polygonOffsetUnits
        );

        var reflected = object._modelViewMatrix.isReflected();

        this.setMaterialFaces(material, reflected);

        this.renderBuffer(camera, lights, fog, material, buffer, object);

        if ((this._outlineEnabled || material.outline) &&
          !material.wireframe &&
          material.shaderID !== "basic" &&
          material.opacity !== 0.0 &&
          !object.geometry?.alpha) {
          // ^ per-vertex-alpha meshes (issue #166) draw NO outline: the outline material is
          // opaque, so it would overpaint the very translucency the mesh exists to render.
          let outmat: any = this._outlineMaterial;
          if (material.shaderID == "sphereimposter") {
            outmat = this._outlineSphereImposterMaterial;
          } else if (material.shaderID == "stickimposter") {
            outmat = this._outlineStickImposterMaterial;
          }

          this.renderBuffer(
            camera,
            lights,
            fog,
            outmat,
            buffer,
            object
          );
        }
      }
    }
  }

  private renderSprites(scene, camera, inFront) {
    // Reset state once regardless
    // This should also fix cartoon render bug (after transparent surface
    // render)

    this._currentGeometryGroupHash = -1;
    this._currentProgram = null;
    this._currentCamera = null;
    this._oldDepthWrite = -1;
    this._oldDepthTest = -1;
    this._oldDoubleSided = -1;
    this._currentMaterialId = -1;
    this._oldFlipSided = -1;
    this._lightsNeedUpdate = true;

    this.sprites.render(scene, camera, this._currentWidth, this._currentHeight, inFront);

    // Reset state a
    this._currentGeometryGroupHash = -1;
    this._currentProgram = null;
    this._currentCamera = null;
    this._oldDepthWrite = -1;
    this._oldDepthTest = -1;
    this._oldDoubleSided = -1;
    this._currentMaterialId = -1;
    this._oldFlipSided = -1;
  }
}
