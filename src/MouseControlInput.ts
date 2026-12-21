import { assertNever } from './MouseControls';
import type { MouseDragAction, MouseWheelAction, MouseModifierState, ResolvedDragBinding, ResolvedWheelBinding } from './MouseControls';

/**
 * Viewport-normalized and pixel drag distances, before sensitivity or inversion.
 * @ignore
 */
export interface MouseDragInput {
    dx: number;
    dy: number;
    pixelDx: number;
    pixelDy: number;
    startX: number;
    startY: number;
    x: number;
    y: number;
}

/**
 * Camera-independent drag operation. Translation uses pixels; clipping amounts use model units.
 * @ignore
 */
export interface DragMotion {
    action: Exclude<MouseDragAction, 'zoomRoll'>;
    dx: number;
    dy: number;
    amount: number;
    angle: number;
    resetZoomAndRotation: boolean;
}

/**
 * Browser wheel fields needed for normalization, without depending on DOM event classes.
 * @ignore
 */
export interface MouseWheelInput extends MouseModifierState {
    deltaY?: number;
    deltaMode?: number;
    wheelDelta?: number;
    detail?: number;
}

/**
 * Zoom amounts multiply camera distance; clipping amounts use model units; roll uses radians.
 * @ignore
 */
export interface WheelMotion {
    action: MouseWheelAction;
    amount: number;
    angle: number;
}

/**
 * Fill a reusable motion buffer without changing the viewer or its drag-start state.
 * Every field is reset so the buffer can be reused across different actions.
 * @ignore
 */
export function resolveDragMotion(binding: ResolvedDragBinding, input: MouseDragInput, out: DragMotion): void {
    out.action = 'none';
    out.dx = out.dy = out.amount = out.angle = 0;
    out.resetZoomAndRotation = false;
    const speed = binding.sensitivity * (binding.invert ? -1 : 1);
    const dx = input.dx * speed, dy = input.dy * speed;
    const scalar = binding.axis === 'x' ? dx : dy;
    const rollAngle = (binding.axis === 'y' ? dy : dx) * Math.PI * 2;
    const action = binding.action;
    switch (action) {
        case 'none':
            return;
        case 'rotate': {
            if (binding.edgeRoll && Math.hypot(input.startX, input.startY) >= 0.8) {
                const angle = Math.atan2(input.y, input.x) - Math.atan2(input.startY, input.startX);
                out.action = 'roll';
                out.angle = Math.atan2(Math.sin(angle), Math.cos(angle)) * speed;
                return;
            }
            out.action = action;
            out.dx = dx;
            out.dy = dy;
            return;
        }
        case 'slab':
            out.action = action;
            out.dx = dx;
            out.dy = dy;
            return;
        case 'translate':
            out.action = action;
            out.dx = input.pixelDx * speed;
            out.dy = input.pixelDy * speed;
            return;
        case 'roll':
            out.action = action;
            out.angle = rollAngle;
            return;
        case 'zoomRoll':
            // Rechoose the dominant axis from both original transforms on every move.
            out.resetZoomAndRotation = true;
            if (Math.abs(dx) > Math.abs(dy)) {
                out.action = 'roll';
                out.angle = rollAngle;
            } else {
                out.action = 'zoom';
                out.amount = scalar;
            }
            return;
        case 'zoom':
        case 'focus':
        case 'zoomSlab':
        case 'translateZ':
            out.action = action;
            out.amount = scalar;
            return;
        case 'slabNear':
        case 'slabFar':
        case 'slabTranslate':
        case 'slabWidth':
            out.action = action;
            out.amount = scalar * 100;
            return;
        default:
            return assertNever(action);
    }
}

function wheelDelta(event: MouseWheelInput, height: number): number {
    let delta = 0;
    if (Number.isFinite(event.deltaY)) {
        delta = event.deltaY * (event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? height : 1) / 400;
    } else if (Number.isFinite(event.wheelDelta)) delta = -event.wheelDelta / 400;
    else if (Number.isFinite(event.detail)) delta = event.detail / 10;
    return Math.max(-1, Math.min(1, delta));
}

/**
 * Fill a reusable wheel buffer, retaining the original arithmetic for the default preset.
 * Every field is reset so the buffer can be reused across different actions.
 * @ignore
 */
export function resolveWheelMotion(binding: ResolvedWheelBinding, event: MouseWheelInput, height: number, out: WheelMotion): void {
    out.action = 'none';
    out.amount = out.angle = 0;
    const action = binding.action;
    if (action === 'none') return;
    const speed = binding.sensitivity * (binding.invert ? -1 : 1);
    if (binding.legacyWheel) {
        const mult = (event.ctrlKey ? -1 : 1) * speed;
        let amount = 0;
        if (event.detail) amount = mult * event.detail / 10;
        else if (event.wheelDelta) {
            const damped = event.wheelDelta * 600 / (event.wheelDelta + 600);
            amount = -mult * damped / 400;
        } else if (Number.isFinite(event.deltaY)) amount = mult * wheelDelta(event, height);
        // Even zero input historically clamped the zoom and requested a redraw.
        out.action = 'zoom';
        out.amount = amount;
        return;
    }
    const delta = wheelDelta(event, height) * speed;
    if (!Number.isFinite(delta) || delta === 0) return;
    switch (action) {
        case 'zoom':
        case 'zoomSlab':
            out.action = action;
            out.amount = -delta;
            return;
        case 'roll':
            out.action = action;
            out.angle = delta * Math.PI;
            return;
        case 'slabNear':
        case 'slabFar':
        case 'slabTranslate':
        case 'slabWidth':
            out.action = action;
            out.amount = delta * 100;
            return;
        default:
            return assertNever(action);
    }
}
