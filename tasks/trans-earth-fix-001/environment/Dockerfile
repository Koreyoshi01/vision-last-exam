FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends g++ && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir numpy==2.6.0 scipy==1.18.1 pillow==13.0.0 opencv-python-headless==5.1.0.95
WORKDIR /workspace
COPY assets/ /workspace/
CMD ["sleep", "infinity"]
