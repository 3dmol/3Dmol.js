/** Extract the structure format, including compression, from a filename or URL. */
export function structureFormat(name = ''): string {
    const filename = name.split(/[?#]/, 1)[0].split('/').pop().toLowerCase();
    return /(?:^|\.)([^.]+(?:\.gz)?)$/.exec(filename)?.[1] || '';
}

export function isPSEFormat(name: string): boolean {
    return /^pse(?:\.gz)?$/.test(structureFormat(name));
}

export function isBinaryFormat(name: string): boolean {
    return /^(?:bcif|mmtf|pse)$|\.gz$/.test(structureFormat(name));
}
