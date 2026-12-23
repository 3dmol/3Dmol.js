import { Matrix3, Vector3 } from "../WebGL";
import { AtomSpec } from "specs";
import { ParserOptionsSpec } from "./ParserOptionsSpec";
import { assignBonds } from "./utils/assignBonds";

/**
 * Parse a lammps trajectory file from str and create atoms
 * 
 * @category Parsers
*/
const dic: Record<string,string> = {
    id: "serial",
    type: "atom",
    element: "elem",
    q: "charge",
    radius: "radius",
    x: "x",
    xu: "x",
    xs: "x",
    xsu: "x",
    y: "y",
    yu: "y",
    ys: "y",
    ysu: "y",
    z: "z",
    zu: "z",
    zs: "z",
    zsu: "z",
  };

// Columns holding positions as fractions of the simulation box
const scaledColumns = new Set(["xs", "xsu", "ys", "ysu", "zs", "zsu"]);

/**
 * Read the origin and edge vectors (as matrix columns) of the simulation box
 * from an "ITEM: BOX BOUNDS" header and the three lines after it.
 */
function parseBox(header: string, rows: string[]) {
  const [a, b, c] = rows.map((row) => row.trim().split(/\s+/).map(parseFloat));
  if (header.includes("abc origin")) {
    // general triclinic: each row is an edge vector and an origin component
    return {
      origin: new Vector3(a[3], b[3], c[3]),
      matrix: new Matrix3(a[0], b[0], c[0], a[1], b[1], c[1], a[2], b[2], c[2]),
    };
  }
  let xy = 0, xz = 0, yz = 0;
  if (header.includes("xy xz yz")) {
    xy = a[2];
    xz = b[2];
    yz = c[2];
  }
  // the bounds enclose the tilted box, so remove the tilt to get its own limits
  const xlo = a[0] - Math.min(0, xy, xz, xy + xz);
  const xhi = a[1] - Math.max(0, xy, xz, xy + xz);
  const ylo = b[0] - Math.min(0, yz);
  const yhi = b[1] - Math.max(0, yz);
  return {
    origin: new Vector3(xlo, ylo, c[0]),
    matrix: new Matrix3(xhi - xlo, xy, xz, 0, yhi - ylo, yz, 0, 0, c[1] - c[0]),
  };
}

export function LAMMPSTRJ(str: string, options: ParserOptionsSpec) {
  const atoms: AtomSpec[][] = [];
  const lines = str.split(/\r?\n|\r/);
  let offset = 0;
  let atomCount = 0;
  let start = 0;
  while (start < lines.length - 9) {
    let box: ReturnType<typeof parseBox> | undefined;
    for (var j = start; j < lines.length; j++) {
      if (lines[j].match(/ITEM: NUMBER OF ATOMS/))
        atomCount = parseInt(lines[j + 1]);
      if (lines[j].match(/ITEM: BOX BOUNDS/))
        box = parseBox(lines[j], lines.slice(j + 1, j + 4));
      if (lines[j].match(/ITEM: ATOMS/)) {
        offset = j + 1;
        break;
      }
    }
    const types = lines[offset - 1].replace("ITEM: ATOMS ", "").split(" ");
    atoms.push([]);
    for (let j = offset; j < offset + atomCount; j++) {
      const atom: AtomSpec = {};
      const properties = {};
      const scaled: Partial<Record<"x" | "y" | "z", number>> = {};
      const tokens = lines[j].split(" ");
      for (let k = 0; k < tokens.length; k++) {
        const prop = dic[types[k]];
        if (prop !== undefined) {
          if (prop === "serial") atom[prop] = parseInt(tokens[k]);
          else if (prop === "x" || prop === "y" || prop === "z") {
            atom[prop] = parseFloat(tokens[k]);
            if (scaledColumns.has(types[k])) scaled[prop] = atom[prop];
            else delete scaled[prop];
          }
          else if (prop === "charge" || prop === "radius")
            properties[prop] = parseFloat(tokens[k]);
          else atom[prop] = tokens[k];
        }
        atom.properties = properties;
        atom.bonds = [];
        atom.bondOrder = [];
      }
      if (box) {
        const position = new Vector3(scaled.x ?? 0, scaled.y ?? 0, scaled.z ?? 0)
          .applyMatrix3(box.matrix)
          .add(box.origin);
        for (const axis in scaled) atom[axis] = position[axis];
      }
      atoms[atoms.length - 1][j - offset] = atom;
    }
    start = offset + atomCount - 1;
  }
  if (options.assignBonds) {
    for (let i = 0; i < atoms.length; i++) assignBonds(atoms[i], options);
  }
  return atoms;
}
