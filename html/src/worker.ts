// Must stay a classic script (no top-level import/export): pepin.js needs importScripts.
interface PepinModule {
    noInitialRun: boolean;
    stdin(): null;
    print(text: string): void;
    printErr(text: string): void;
    onRuntimeInitialized(): void;
    locateFile(path: string): string;
    FS?: { writeFile(path: string, data: string): void };
    callMain?(args: string[]): number;
}

const send = (m: import('./messages').WorkerMessage) => postMessage(m);
const siteUrl = (path: string) => new URL(`../${path}`, self.location.href).href;

var Module: PepinModule = {
    noInitialRun: true,
    stdin: () => null,
    print: text => send({ type: 'output', content: text }),
    printErr: text => console.error('Error:', text),
    onRuntimeInitialized: () => send({ type: 'ready' }),
    locateFile: siteUrl,
};

self.onmessage = (e: MessageEvent<import('./messages').RunRequest>) => {
    try {
        Module.FS!.writeFile('/input.dnf', e.data.input);
        Module.callMain!([...e.data.args, '/input.dnf']);
        send({ type: 'done' });
    } catch (err) {
        send({ type: 'error', content: String(err) });
    }
};

importScripts(siteUrl('pepin.js'));
