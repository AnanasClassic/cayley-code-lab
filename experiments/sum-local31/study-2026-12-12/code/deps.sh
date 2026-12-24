set -ex
python3 -m venv --without-pip boot
curl -fsSL https://bootstrap.pypa.io/get-pip.py -o get-pip.py
boot/bin/python get-pip.py --disable-pip-version-check uv
export UV_NATIVE_TLS=true
boot/bin/uv venv --python 3.12 env
boot/bin/uv pip install --python env/bin/python numpy==2.5.5 numba==0.68.1 scipy==1.18.1 stim==1.16.0 ldpc==2.4.1 pymatching
boot/bin/uv pip install --python env/bin/python --no-deps codedistance==0.0.6 sisyphus-qec==0.2.1
echo READY
