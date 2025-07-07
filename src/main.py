import os
import typing
from app_dev import app, init_everything
from fastapi.staticfiles import StaticFiles

# Custom StaticFiles to handle incorrect paths starting with '/'
class SafeStaticFiles(StaticFiles):
    def lookup_path(self, path: str) -> typing.Tuple[str, typing.Optional[os.stat_result]]:
        # lstrip('/') to prevent os.path.join from treating the path as absolute
        return super().lookup_path(path.lstrip('/'))

# Ensure the static directory exists before mounting
os.makedirs("reference_data", exist_ok=True)

# Mount the static directory using the new SafeStaticFiles class
app.mount("/reference_data", SafeStaticFiles(directory="reference_data"), name="reference_data")

init_everything(app)