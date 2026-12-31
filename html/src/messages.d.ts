export interface RunRequest { input: string; args: string[] }

export type WorkerMessage =
    | { type: 'ready' }
    | { type: 'output'; content: string }
    | { type: 'done' }
    | { type: 'error'; content: string };
