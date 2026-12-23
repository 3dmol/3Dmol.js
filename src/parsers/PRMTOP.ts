// @ts-nocheck

/**
 * Parse a prmtop file from str and create atoms
 * 
 * @param {string}
 *            str
 * @param {ParserOptionsSpec}
 *            options - noSecondaryStructure (do not compute ss)
 * @category Parsers
*/

export function PRMTOP(str: string /*, options*/) {
  var atoms = [];
  var count = 0;
  var lines = str.split(/\r?\n|\r/);
  if (lines.length > 0 && lines[0].includes("VERSION")) {
    var sectionList = lines.filter(function (line) {
      //store the relevant section lists
      return (
        line.includes("POINTERS") ||
        line.includes("ATOM_NAME") ||
        line.includes("CHARGE") ||
        line.includes("RADII") ||
        line.includes("BONDS_INC_HYDROGEN") ||
        line.includes("BONDS_WITHOUT_HYDROGEN") ||
        line.includes("RESIDUE_LABEL") ||
        line.includes("RESIDUE_POINTER")
      );
    });
    var index = getIndex("POINTERS");
    if (index == -1) return [];
    var col = getColEleSize(index);
    var atomCount = parseInt(lines[index + 1].slice(0, col[1]));
    let resCount = parseInt(lines[index + 2].slice(col[1], col[0] + col[1]));
    if (isNaN(atomCount) || atomCount <= 0) return [];
    index = getIndex("ATOM_NAME");
    if (index == -1) return [];
    col = getColEleSize(index);
    var noOfCol = col[0];
    for (let i = 0; i < atomCount / col[0]; i++) {
      if (i == parseInt(atomCount / col[0])) noOfCol = atomCount % col[0];
      for (let j = 0; j < noOfCol; j++) {
        let atom = {};
        let properties = { charge: "", radii: "" };
        atom.serial = count;
        atom.x = 0;
        atom.y = 0;
        atom.z = 0;
        atom.atom = lines[index + 1].slice(col[1] * j, col[1] * (j + 1)).trim();
        atom.elem = lines[index + 1].slice(col[1] * j, col[1] * j + 1).trim();
        atom.properties = properties;
        atom.bonds = [];
        atom.bondOrder = [];
        atom.index = atoms.length;

        atoms.push(atom);
        count++;
      }
      index++;
    }
    index = getIndex("CHARGE");
    if (index != -1) {
      col = getColEleSize(index);
      count = 0;
      noOfCol = col[0];
      for (let i = 0; i < atomCount / col[0]; i++) {
        if (i == parseInt(atomCount / col[0])) noOfCol = atomCount % col[0];
        for (let j = 0; j < noOfCol; j++) {
          atoms[count].properties.charge = parseFloat(
            lines[index + 1].slice(col[1] * j, col[1] * (j + 1))
          );
          count++;
        }
        index++;
      }
    }

    index = getIndex("RESIDUE_POINTER");
    var resstarts = [];
    if (index != -1) {
      col = getColEleSize(index);
      noOfCol = col[0];
      index += 1;
      for (let i = 0; i < resCount / col[0]; i++) {
        if (i == parseInt(resCount / col[0])) noOfCol = resCount % col[0];
        for (let j = 0; j < noOfCol; j++) {
          resstarts.push(parseInt(lines[index].slice(col[1] * j, col[1] * (j + 1))));
        }
        index++;
      }
      index = getIndex("RESIDUE_LABEL");
      if (index != -1) {
        let resnames = []
        col = getColEleSize(index);
        noOfCol = col[0];
        index += 1;
        for (let i = 0; i < resCount / col[0]; i++) {
          if (i == parseInt(resCount / col[0])) noOfCol = resCount % col[0];
          for (let j = 0; j < noOfCol; j++) {
            resnames.push(lines[index].slice(col[1] * j, col[1] * (j + 1)).trim());
          }
          index++;
        }

        let curres = 0;
        let resi = 0;
        let resn = '';
        resstarts.push(atoms.length+1);
        for(let i = 0; i < atoms.length; i++) {
          if(i+1 >= resstarts[curres]) {
            resn = resnames[curres];
            curres += 1;
            resi += 1;
          }
          atoms[i].resi = resi;
          atoms[i].resn = resn;
        }
      }
    }
    index = getIndex("RADII");
    if (index != -1) {
      col = getColEleSize(index);
      count = 0;
      noOfCol = col[0];
      for (let i = 0; i < atomCount / col[0]; i++) {
        if (i == parseInt(atomCount / col[0])) noOfCol = atomCount % col[0];
        for (let j = 0; j < noOfCol; j++) {
          atoms[count].properties.radii = parseFloat(
            lines[index + 1].slice(col[1] * j, col[1] * (j + 1))
          );
          count++;
        }
        index++;
      }
    }
    readBonds("BONDS_WITHOUT_HYDROGEN");
    readBonds("BONDS_INC_HYDROGEN");
  } else {
    return [];
  }

  // Each bond is three integers: the coordinate offset (3 * index) of both atoms and the bond type.
  function readBonds(section) {
    let index = getIndex(section);
    if (index == -1) return;
    const size = getColEleSize(index)[1];
    const values = [];
    for (index++; index < lines.length && !lines[index].match(/^%FLAG/); index++) {
      const line = lines[index].trimEnd();
      for (let j = 0; j < line.length; j += size) {
        values.push(parseInt(line.slice(j, j + size)));
      }
    }
    for (let i = 0; i + 2 < values.length; i += 3) {
      const from = values[i] / 3;
      const to = values[i + 1] / 3;
      atoms[from].bonds.push(to);
      atoms[from].bondOrder.push(1);
      atoms[to].bonds.push(from);
      atoms[to].bondOrder.push(1);
    }
  }

  function getIndex(section) {
    var index = lines.indexOf(
      sectionList.filter(function (line) {
        return line.includes(section);
      })[0]
    ); //returns the index of the line containing FLAG POINTERS
    if (Number.isInteger(index) && index > 0) {
      while (!lines[index].includes("FORMAT"))
        //doing this so as to take comments into consideration
        index++;
      return index;
    } else {
      return -1;
    }
  }
  function getColEleSize(i) {
    var numberOfCol = lines[i].match(/\((\d*)\S*/); // stores the number of columns
    var elementSize = lines[i].match(/[a-zA-Z](\d*)\)\s*/);
    if (elementSize == null) {
      elementSize = lines[i].match(/[a-zA-Z](\d*)\.\d*\)\s*/); //stores the element size
    }
    return [parseInt(numberOfCol[1]), parseInt(elementSize[1])];
  }
  return [atoms];
}
