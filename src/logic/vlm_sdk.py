

import logging
import datetime
from urllib.parse import urljoin
from typing import Dict, List

import requests
import requests.status_codes


logger = logging.getLogger(__name__)


class VLM_SDK(object):

    def __init__(self, base_url: str, timeout: int = 30) -> None:
        self.request_session = requests.Session()
        self.base_url = base_url
        self.timeout = timeout

    def detect(self, wellname: str, camera_type: str, status: str, timestamp: str) -> Dict:
        """
        Send a detection request to the VLM server.

        Args:
            wellname (str): The well name.
            camera_type (str): The camera type: "top", "bottom", or "side".
            status (str): The status of the detection: "start" or "end".
            timestamp (str): The timestamp of the detection, formatted as "%Y-%m-%d %H:%M:%S".

        Returns:
            Dict: The response from the VLM server.
            example:
            {'status': 'success', 'message': 'Command processed successfully', 'code': 200}
            {'status': 'success', 'message': 'Command processed successfully', 'code': 200, 'data': {'encoded_image': 'base64_encoded_image'}}
            {'status': 'error', 'message': 'Command processed failed', 'code': 400}
        """
        url = urljoin(self.base_url, "/detect")
        data = {
            "wellname": wellname,
            "status": status,
            "camera_type": camera_type,
            "timestamp": timestamp
        }
        response = self.request_session.post(url, json=data, timeout=self.timeout)
        return response.json()

    def start_detection(self, wellname: str, camera_type: str) -> Dict:
        timestamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        return self.detect(wellname, camera_type, "start", timestamp)

    def end_detection(self, wellname: str, camera_type: str) -> Dict:
        timestamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        return self.detect(wellname, camera_type, "end", timestamp)

    def get_redo_commands(self, current_command_index, commands) -> List:
        """According to current command index and command list, get redo command list"""
        url = urljoin(
            self.base_url, '/process_json'
        )
        response = self.request_session.post(
            url,
            json={
                'number': current_command_index,
                'items': commands
            },
            timeout=self.timeout
        )
        return response.json()
