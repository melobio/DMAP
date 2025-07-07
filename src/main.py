from app_dev import app, init_everything
from fastapi.staticfiles import StaticFiles
from starlette.responses import FileResponse, StreamingResponse

app.mount("/reference_data", StaticFiles(directory="reference_data"), name="reference_data")

init_everything(app)
