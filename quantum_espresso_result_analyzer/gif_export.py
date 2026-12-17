"""GIF encoding shared by the frequency-mode and trajectory animation dialogs.

Kept free of PySide6 so it can be regression-tested without stubbing Qt.
"""

try:
    from PIL import Image

    HAS_PIL = True
except ImportError:
    Image = None
    HAS_PIL = False


#: Frames a trajectory GIF holds by default: each frame is a full screenshot
#: kept in memory until the GIF is written.
MAX_GIF_FRAMES = 500


def gif_stride(n_steps, max_frames=MAX_GIF_FRAMES):
    """The smallest step stride that keeps a GIF of *n_steps* to *max_frames* frames."""
    if n_steps <= max_frames or max_frames < 2:
        return 1
    return -(-(n_steps - 1) // (max_frames - 1))


def gif_frame_indices(n_steps, stride):
    """Every *stride*-th step from the first, and always the last one."""
    stride = max(1, int(stride))
    indices = list(range(0, n_steps, stride))
    if indices and indices[-1] != n_steps - 1:
        indices.append(n_steps - 1)
    return indices


def _gif_frame(img, transparent, use_hq):
    """One captured screenshot in the mode it is written to the GIF."""
    if use_hq:
        if transparent:
            # Alpha preservation with adaptive palette
            alpha = img.convert("RGBA").split()[3]
            img_rgb = img.convert("RGB")
            # Quantize to 255 colors to leave room for transparency
            img_p = img_rgb.convert("P", palette=Image.Palette.ADAPTIVE, colors=255)
            # Set transparency
            mask = Image.eval(alpha, lambda a: 255 if a <= 128 else 0)
            img_p.paste(255, mask)
            img_p.info["transparency"] = 255
            return img_p
        return img.convert("P", palette=Image.Palette.ADAPTIVE, colors=256)
    if transparent:
        return img.convert("RGBA")
    return img.convert("RGB")


def encode_frames_to_gif(images, path, fps, transparent, use_hq):
    """Convert captured plotter screenshots into a GIF and write it to path."""
    # GIF stores whole centiseconds, and viewers play delays under 2 cs at 10 cs.
    duration = max(20, round(100 / fps) * 10)
    # Converted one at a time as Pillow writes them, not all up front.
    frames = (_gif_frame(img, transparent, use_hq) for img in images)
    first = next(frames, None)
    if first is None:
        raise ValueError("No frames were captured for the GIF")
    first.save(
        path,
        save_all=True,
        append_images=frames,
        duration=duration,
        loop=0,
        disposal=2,
    )
