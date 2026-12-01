// Compiles the TypeScript modules and copies the static files. No bundler.
import { execFileSync } from 'node:child_process';
import { cpSync, rmSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

const here = fileURLToPath(new URL('.', import.meta.url));
rmSync(here + 'dist', { recursive: true, force: true });
execFileSync(process.execPath, [here + 'node_modules/typescript/bin/tsc', '-p', here + 'tsconfig.build.json'], { stdio: 'inherit' });
cpSync(here + 'public', here + 'dist', { recursive: true });
