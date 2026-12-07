"""
@author: mx
@file: test_ping.py
@time: 2026/12/7 14:10
@description: swanlab ping 命令的服务器与指标服务探活展示测试
"""

import responses
from click.testing import CliRunner, Result

from swanlab.cli.ping import ping

API = "https://api.swanlab.cn/api"


def ping_with_metrics(status: int, body: str = "I'm ok!") -> Result:
    """服务器连通性正常，指标服务健康接口返回指定的状态码与正文。"""
    with responses.RequestsMock() as rsps:
        rsps.add(responses.GET, API, body="OK", status=200)
        rsps.add(responses.GET, API + "/house/health", body=body, status=status)
        return CliRunner().invoke(ping, [])


def test_metrics_service_is_ok():
    result = ping_with_metrics(200)

    assert result.exit_code == 0
    assert "Server OK · https://api.swanlab.cn" in result.output
    assert "Metrics OK · https://api.swanlab.cn" in result.output


def test_legacy_server_without_metrics_health():
    result = ping_with_metrics(404, body="404 page not found")

    assert result.exit_code == 0
    assert "Metrics N/A (legacy server)" in result.output


def test_metrics_service_missing_behind_gateway():
    # 网关找不到指标服务时请求被转给其他服务，返回的 404 不代表后端是旧版本
    result = ping_with_metrics(404, body='{"status":404,"message":"Not Found","code":"Not_Found"}')

    assert result.exit_code == 0
    assert "Metrics HTTP 404" in result.output
    assert "legacy" not in result.output


def test_metrics_service_error():
    result = ping_with_metrics(503)

    assert result.exit_code == 0
    assert "Metrics HTTP 503" in result.output
