export function el<T extends Element = HTMLElement>(id: string): T {
    const e = document.getElementById(id);
    if (!e) throw new Error(`no element #${id}`);
    return e as unknown as T;
}
