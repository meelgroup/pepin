import { el } from './dom.js';
import type { RunRequest, WorkerMessage } from './messages';

const input = el<HTMLTextAreaElement>('input-content');
const output = el('output');
const status = el('status');
const runButton = el<HTMLButtonElement>('run-button');
const cancelButton = el<HTMLButtonElement>('cancel-button');

let worker: Worker | null = null;

function finish(message: string): void {
    worker?.terminate();
    worker = null;
    status.textContent = message;
    runButton.disabled = false;
    cancelButton.disabled = true;
}

function run(): void {
    const formula = input.value;
    if (!formula.trim()) {
        output.textContent = 'Error: Please enter input content';
        return;
    }
    const repr = document.querySelector<HTMLInputElement>('input[name="repr"]:checked')?.value ?? 'auto';

    output.textContent = '';
    status.textContent = 'Running…';
    runButton.disabled = true;
    cancelButton.disabled = false;

    worker = new Worker(new URL('worker.js', import.meta.url));
    worker.onerror = e => {
        output.textContent += `Error: ${e.message || 'could not load pepin.js'}\n`;
        finish('Failed');
    };
    worker.onmessage = (e: MessageEvent<WorkerMessage>) => {
        const m = e.data;
        switch (m.type) {
            case 'ready': {
                const request: RunRequest = { input: formula, args: ['--sparse', repr] };
                worker?.postMessage(request);
                break;
            }
            case 'output':
                output.textContent += m.content + '\n';
                output.scrollTop = output.scrollHeight;
                break;
            case 'done':
                finish('Completed');
                break;
            case 'error':
                output.textContent += `Error: ${m.content}\n`;
                finish('Failed');
                break;
        }
    };
}

runButton.addEventListener('click', run);
cancelButton.addEventListener('click', () => finish('Cancelled'));
