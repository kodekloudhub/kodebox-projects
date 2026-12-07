#!/usr/bin/env bash
# Writes the Caddy config for the results page using this server's current
# public IP (KodeBox IPs change when a server stops and starts).
set -euo pipefail
LAB_HOME="${LAB_HOME:-/home/kk_user/lab}"
IP="$(curl -fsS -m 10 https://checkip.amazonaws.com | tr -d '[:space:]')"
HOST="${IP//./-}.sslip.io"
mkdir -p /etc/caddy
cat > /etc/caddy/Caddyfile <<EOF
$HOST {
	root * $LAB_HOME
	file_server
}

http:// {
	redir https://$HOST{uri}
}
EOF
echo "https://$HOST" > "$LAB_HOME/url.txt"
chmod 644 "$LAB_HOME/url.txt"
