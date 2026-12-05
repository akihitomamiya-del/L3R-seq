# ============================================================
# Claude Code development layer
# Extends the published L3Rseq image (all bioinformatics tools
# included) with dev tooling, the Claude Code and Codex CLIs, and a
# network firewall (address allowlist + hostname egress proxy) for
# safer --dangerously-skip-permissions use. The Codex and Antigravity
# VS Code extensions are listed in devcontainer.json.
# ============================================================
# L3RSEQ_IMAGE_TAG chooses the release of the pipeline image. "latest" here;
# the Claude Code + Bayes config (../claude-code-bayes/) passes a fixed tag.
ARG L3RSEQ_IMAGE_TAG=latest
FROM ghcr.io/akihitomamiya-del/l3rseq:${L3RSEQ_IMAGE_TAG}

ARG TZ
ENV TZ="${TZ:-America/Los_Angeles}"

USER root

# Firewall dependencies + dev tools not in the base image
# (Puppeteer browser libs are already in the base image)
RUN apt-get update && apt-get install -y --no-install-recommends \
    iptables \
    ipset \
    iproute2 \
    dnsutils \
    aggregate \
    jq \
    nano \
    vim \
    man-db \
    bsdmainutils \
    nginx-core \
    libnginx-mod-stream \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# Egress proxy (egress-proxy-start.sh, egress-proxy.conf, egress-allow.txt):
# nginx forwards HTTPS by hostname for services whose addresses change (OpenAI,
# Google). Its workers run as this user, the only one the firewall lets out on
# port 443 to addresses outside the address allowlist. nginx is never started
# with the package's default configuration (policy-rc.d blocks the service).
RUN useradd --system --user-group --no-create-home --home-dir /nonexistent \
        --shell /usr/sbin/nologin egress-proxy

# git-delta for better diffs
ARG GIT_DELTA_VERSION=0.18.2
RUN ARCH=$(dpkg --print-architecture) && \
    wget -q "https://github.com/dandavison/delta/releases/download/${GIT_DELTA_VERSION}/git-delta_${GIT_DELTA_VERSION}_${ARCH}.deb" && \
    dpkg -i "git-delta_${GIT_DELTA_VERSION}_${ARCH}.deb" && \
    rm "git-delta_${GIT_DELTA_VERSION}_${ARCH}.deb"

# Persist bash history across container rebuilds
RUN mkdir -p /commandhistory \
    && touch /commandhistory/.bash_history \
    && chown -R vscode /commandhistory

ENV DEVCONTAINER=true

# Claude, Codex and Antigravity config directories (named volumes in
# devcontainer.json; the Codex extension fails to start if ~/.codex is missing)
# + npm global directory
RUN mkdir -p /home/vscode/.claude /home/vscode/.codex /home/vscode/.gemini /usr/local/share/npm-global && \
    chown -R vscode:vscode /home/vscode/.claude /home/vscode/.codex /home/vscode/.gemini /usr/local/share/npm-global

# Privileged helper scripts + RESTRICTED sudo.
# The base image (mcr.microsoft.com/devcontainers/base) ships the vscode user
# with blanket passwordless sudo (/etc/sudoers.d/vscode = "vscode ALL=(root)
# NOPASSWD:ALL"). That lets any code running as vscode flush the firewall
# (e.g. `sudo iptables -F`) and defeat the egress allowlist, so we REMOVE that
# file and grant sudo for ONLY two entrypoints, without arguments ("" in
# sudoers): start-firewall.sh (the firewall wrapper) and fix-runs-perms.sh (a
# narrow /runs ownership fixer; the volume mounts root-owned).
# init-firewall.sh is deliberately NOT in the allowlist: it opens egress while
# it rebuilds the rules, so `sudo init-firewall.sh` would be an on-demand
# firewall flush. start-firewall.sh therefore refuses to run once the firewall
# is complete in the container (marker chain FW_READY), so it cannot be used
# that way either. egress-proxy-start (/usr/local/sbin) is root-only, for the
# container owner via `docker exec -u 0`. Scripts are chmod 0755 (not
# group-writable) so they can never be tampered with from the vscode side.
# visudo -c: a broken sudoers file would stop the firewall from starting.
COPY .devcontainer/claude-code/init-firewall.sh .devcontainer/claude-code/start-firewall.sh .devcontainer/claude-code/firewall-warning.sh .devcontainer/claude-code/fix-runs-perms.sh /usr/local/bin/
COPY .devcontainer/claude-code/egress-denied.sh /usr/local/bin/egress-denied
COPY .devcontainer/claude-code/container-start-id.sh /usr/local/bin/container-start-id
COPY .devcontainer/claude-code/egress-proxy-start.sh /usr/local/sbin/egress-proxy-start
COPY .devcontainer/claude-code/egress-proxy.conf .devcontainer/claude-code/egress-allow.txt /etc/egress-proxy/
RUN chmod 0755 /usr/local/bin/init-firewall.sh /usr/local/bin/start-firewall.sh /usr/local/bin/firewall-warning.sh /usr/local/bin/fix-runs-perms.sh /usr/local/bin/egress-denied /usr/local/bin/container-start-id /usr/local/sbin/egress-proxy-start && \
    chmod 0755 /etc/egress-proxy && chmod 0644 /etc/egress-proxy/* && \
    rm -f /etc/sudoers.d/vscode && \
    echo 'vscode ALL=(root) NOPASSWD: /usr/local/bin/start-firewall.sh "", /usr/local/bin/fix-runs-perms.sh ""' > /etc/sudoers.d/vscode-firewall && \
    chmod 0440 /etc/sudoers.d/vscode-firewall && \
    visudo -cf /etc/sudoers.d/vscode-firewall

# Puppeteer Chrome (dev-only — headless screenshots for UI testing).
# Use the repo's package files (from build context) so the cached Chrome
# version matches what the repo's puppeteer expects at runtime.
COPY igv_viewer/package.json igv_viewer/package-lock.json /tmp/igv-puppeteer/
RUN cd /tmp/igv-puppeteer \
    && npm install --ignore-scripts \
    && PUPPETEER_CACHE_DIR=/opt/puppeteer-cache npx puppeteer browsers install chrome \
    && chmod -R a+rX /opt/puppeteer-cache \
    && rm -rf /tmp/igv-puppeteer
ENV PUPPETEER_CACHE_DIR=/opt/puppeteer-cache

# ============================================================
# User-level setup (vscode — matches base image user)
# ============================================================
USER vscode

ENV NPM_CONFIG_PREFIX=/usr/local/share/npm-global
ENV PATH=$PATH:/usr/local/share/npm-global/bin
ENV SHELL=/bin/zsh
ENV EDITOR=nano
ENV VISUAL=nano

# Powerlevel10k shell with plugins
ARG ZSH_IN_DOCKER_VERSION=1.2.0
RUN sh -c "$(wget -O- https://github.com/deluan/zsh-in-docker/releases/download/v${ZSH_IN_DOCKER_VERSION}/zsh-in-docker.sh)" -- \
    -p git \
    -a "export PROMPT_COMMAND='history -a' && export HISTFILE=/commandhistory/.bash_history" \
    -x

# Re-initialize conda for zsh (zsh-in-docker overwrites ~/.zshrc) and wire up
# the firewall status warning so every new shell sees it if the firewall
# failed to initialize.
RUN /opt/miniforge/bin/conda init zsh \
    && sed -i 's/POWERLEVEL9K_LEFT_PROMPT_ELEMENTS=(user/POWERLEVEL9K_LEFT_PROMPT_ELEMENTS=(anaconda user/' ~/.zshrc \
    && echo '' >> ~/.zshrc \
    && echo '# Firewall status banner (set by /usr/local/bin/start-firewall.sh)' >> ~/.zshrc \
    && echo '[ -f /usr/local/bin/firewall-warning.sh ] && . /usr/local/bin/firewall-warning.sh' >> ~/.zshrc

# Install Claude Code CLI
ARG CLAUDE_CODE_VERSION=latest
RUN npm install -g @anthropic-ai/claude-code@${CLAUDE_CODE_VERSION}

# Install OpenAI Codex CLI (the npm package brings the native binary; the VS
# Code extension openai.chatgpt has its own copy). Login and settings live in
# ~/.codex; config.toml is seeded from codex-config.toml by postCreateCommand.
ARG CODEX_VERSION=latest
RUN npm install -g @openai/codex@${CODEX_VERSION}
