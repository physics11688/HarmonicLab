import os, pathlib, shutil, sys
import imageio_ffmpeg
if shutil.which("ffmpeg"):
    print("Using existing ffmpeg")
else:
    dest=pathlib.Path(os.environ["RUNNER_TEMP"])/"harmoniclab-ffmpeg"
    dest.mkdir(exist_ok=True)
    target=dest/("ffmpeg.exe" if sys.platform=="win32" else "ffmpeg")
    shutil.copy2(imageio_ffmpeg.get_ffmpeg_exe(),target)
    target.chmod(0o755)
    with open(os.environ["GITHUB_PATH"],"a",encoding="utf-8") as f:
        f.write(str(dest)+"\n")
    print("Prepared ffmpeg")
