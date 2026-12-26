# Thin Layer-2/Layer-3 artifact-contract wrapper around the immutable 5cef4d36
# image. No C++ is compiled and nothing already in /opt/gutibm is replaced.
#
#   docker build -f deploy/aws/layer2/Dockerfile -t gutibm:layer2-wrapper-local deploy/aws/layer2
ARG BASE_IMAGE=994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f
FROM ${BASE_IMAGE}

ARG BASE_IMAGE
ARG GUTIBM_BINARY_SHA256=654a266bc84ae05c29d86617b5464c9fccb90d29d2866884f26031bae7552d85
ARG LAYER1_ENTRY_SHA256=a77c724c4ae5b4a3b5f3dd9093a7aa4c1ab11c043b80097f25ce0fd52ee03dd1

COPY --chown=root:root --chmod=755 layer2_entry.py /opt/gutibm/layer2_entry.py

# Fail the build if the base does not carry the exact binary and Layer-1 entrypoint.
RUN echo "${GUTIBM_BINARY_SHA256}  /opt/gutibm/gut_ibm" | sha256sum -c - \
 && echo "${LAYER1_ENTRY_SHA256}  /opt/gutibm/entry.sh" | sha256sum -c -

ENV GUTIBM_BASE_IMAGE=${BASE_IMAGE} \
    GUTIBM_BINARY_SHA256=${GUTIBM_BINARY_SHA256}
USER gutibm
ENTRYPOINT ["python3", "/opt/gutibm/layer2_entry.py"]
