#!/usr/bin/env python3
"""EchoNet-Dynamic beat-to-beat EF on a folder of 4CV DICOM loops.
Output echonet_reg_ef.csv: filename, reg_ef (mean of the per-beat EF, %).

python echonet_pipeline.py --input-dir DICOM_FOLDER --output-dir OUT_FOLDER \
    --weights deeplabv3_resnet50_random.pt --ef-weights r2plus1d_18_32_2_pretrained.pt

only .dcm files with "4cv" in the name are used, change with --pattern
name the files e.g. 001_base_4cv.dcm and 001_fu_4cv.dcm, the csv keeps the file name
run baseline and follow-up together, mean/SD for normalisation is taken over all videos of one run
"""

import argparse
import csv
import os
import platform
import sys
import tempfile
import traceback
from pathlib import Path

import cv2
import numpy as np
import pydicom
import scipy
import scipy.signal
import skimage
import torch
import torchvision


CROP_SIZE = 112
EF_CLIP_FRAMES = 32
EF_CLIP_PERIOD = 2
ES_OFFSET = 32        # start = es - 32, as in beat_by_beat_analysis.R
VIDEO_CODEC = "FFV1"  # lossless


def loadvideo(filename: str) -> np.ndarray:
    # same as echonet.utils.loadvideo, returns (3, frames, h, w)
    if not os.path.exists(filename):
        raise FileNotFoundError(filename)
    capture = cv2.VideoCapture(filename)
    frame_count = int(capture.get(cv2.CAP_PROP_FRAME_COUNT))
    frame_width = int(capture.get(cv2.CAP_PROP_FRAME_WIDTH))
    frame_height = int(capture.get(cv2.CAP_PROP_FRAME_HEIGHT))

    v = np.zeros((frame_count, frame_height, frame_width, 3), np.uint8)
    for count in range(frame_count):
        ret, frame = capture.read()
        if not ret:
            raise ValueError(f"Failed to load frame #{count} of {filename}.")
        v[count] = cv2.cvtColor(frame, cv2.COLOR_BGR2RGB)
    capture.release()
    return v.transpose((3, 0, 1, 2))


def compute_mean_and_std(avi_paths):
    # mean and sd per channel over all frames of all videos
    n = 0
    s1 = np.zeros(3, dtype=np.float64)
    s2 = np.zeros(3, dtype=np.float64)
    for avi_path in avi_paths:
        flat = loadvideo(str(avi_path)).astype(np.float64).reshape(3, -1)
        n += flat.shape[1]
        s1 += flat.sum(axis=1)
        s2 += (flat ** 2).sum(axis=1)
    mean = s1 / n
    std = np.sqrt(s2 / n - mean ** 2)
    return mean.astype(np.float32), std.astype(np.float32)


def load_normalised(avi_path: Path, mean, std) -> np.ndarray:
    video = loadvideo(str(avi_path)).astype(np.float32)
    return (video - mean.reshape(3, 1, 1, 1)) / std.reshape(3, 1, 1, 1)


def _mask_sector(frame):
    # sector mask as in ConvertDICOMToAVI.ipynb
    dimension = frame.shape[0]
    m1, m2 = np.meshgrid(np.arange(dimension), np.arange(dimension))
    sector = (m1 + m2) > (dimension // 2 + dimension // 10)
    sector *= (m1 - m2) < (dimension // 2 + dimension // 10)
    return cv2.bitwise_and(frame, frame, mask=sector.astype(np.int8))


def convert_dicom_to_avi(dicom_path: Path, output_dir: Path, crop_size: int = CROP_SIZE) -> Path:
    dataset = pydicom.dcmread(str(dicom_path), force=True)
    array = dataset.pixel_array
    if array.ndim == 3:  # (frames, H, W) grayscale
        array = array[..., np.newaxis]

    # crop empty rows at the top
    row_mean = array[0].mean(axis=(1, 2))
    nonzero_rows = np.where(row_mean >= 1)[0]
    y_crop = int(nonzero_rows[0]) if nonzero_rows.size else 0
    array = array[:, y_crop:, :, :]

    # crop to a square field of view
    h, w = array.shape[1], array.shape[2]
    bias = int(abs(h - w) / 2)
    if bias > 0:
        if h < w:
            array = array[:, :, bias:-bias, :]
        else:
            array = array[:, bias:-bias, :, :]
    frames, side, side_w, _ = array.shape
    assert side == side_w, "post-crop frame is not square"
    margin = int(side / 10)

    fps = 30.0
    try:
        fps = float(dataset[(0x18, 0x40)].value)
    except Exception:
        pass

    output_dir.mkdir(parents=True, exist_ok=True)
    avi_path = output_dir / f"{dicom_path.stem}.avi"
    writer = cv2.VideoWriter(str(avi_path), cv2.VideoWriter_fourcc(*VIDEO_CODEC), fps, (crop_size, crop_size))
    if not writer.isOpened():
        raise RuntimeError(f"OpenCV cannot write {VIDEO_CODEC} video on this system")

    written = []
    for i in range(frames):
        small = array[i, margin:side - margin, margin:side - margin, 0]
        resized = cv2.resize(small, (crop_size, crop_size), interpolation=cv2.INTER_CUBIC)
        masked = _mask_sector(resized)
        if masked.dtype != np.uint8:
            masked = np.clip(masked, 0, 255).astype(np.uint8)
        written.append(masked)
        writer.write(cv2.merge([masked, masked, masked]))
    writer.release()

    # check lossless
    readback = loadvideo(str(avi_path))
    if readback.shape[1] != len(written) or any(
        not np.array_equal(readback[0, i], written[i]) for i in range(len(written))
    ):
        raise RuntimeError(f"{avi_path.name}: video is not pixel-identical after writing")
    return avi_path


def _load_state_dict(model, weights_path: Path, device):
    checkpoint = torch.load(str(weights_path), map_location=device, weights_only=False)
    state_dict = checkpoint["state_dict"]
    if any(k.startswith("module.") for k in state_dict):
        state_dict = {k[len("module."):]: v for k, v in state_dict.items()}
    model.load_state_dict(state_dict)
    model.to(device)
    model.eval()
    return model


def load_segmentation_model(weights_path: Path, device):
    model = torchvision.models.segmentation.deeplabv3_resnet50(weights=None, weights_backbone=None, aux_loss=False)
    model.classifier[-1] = torch.nn.Conv2d(
        model.classifier[-1].in_channels, 1, kernel_size=model.classifier[-1].kernel_size
    )
    return _load_state_dict(model, weights_path, device)


def load_ef_model(weights_path: Path, device):
    model = torchvision.models.video.r2plus1d_18(weights=None)
    model.fc = torch.nn.Linear(model.fc.in_features, 1)
    return _load_state_dict(model, weights_path, device)


def lv_area_curve(video: np.ndarray, model, device) -> np.ndarray:
    # lv area per frame (logit > 0)
    frames = video.shape[1]
    sizes = np.zeros(frames, dtype=np.float64)
    with torch.no_grad():
        for start in range(0, frames, 32):
            chunk = video[:, start:start + 32].transpose(1, 0, 2, 3)
            logits = model(torch.from_numpy(np.ascontiguousarray(chunk)).to(device))["out"][:, 0]
            sizes[start:start + logits.shape[0]] = (logits > 0).sum(dim=(1, 2)).cpu().numpy()
    return sizes


def find_systole_frames(size_curve: np.ndarray):
    # es frames, rule from echonet/utils/segmentation.py
    trim_min = sorted(size_curve)[round(len(size_curve) ** 0.05)]
    trim_max = sorted(size_curve)[round(len(size_curve) ** 0.95)]
    trim_range = trim_max - trim_min
    systole, _ = scipy.signal.find_peaks(-size_curve, distance=20, prominence=0.50 * trim_range)
    return sorted(int(f) for f in systole)


def _extract_clip(video: np.ndarray, start: int, frames: int = EF_CLIP_FRAMES, period: int = EF_CLIP_PERIOD):
    # 32 frames, every 2nd; zero padding if video too short, shifted back at the end
    c, f, h, w = video.shape
    span = (frames - 1) * period + 1
    if f < span:
        video = np.concatenate([video, np.zeros((c, span - f, h, w), dtype=video.dtype)], axis=1)
        f = span
    start = min(max(0, int(start)), f - span)
    return video[:, start + period * np.arange(frames)]


def reg_ef_for_video(avi_path: Path, seg_model, ef_model, mean, std, device) -> float:
    video = load_normalised(avi_path, mean, std)
    systole_frames = find_systole_frames(lv_area_curve(video, seg_model, device))
    if not systole_frames:
        raise ValueError("no end-systolic frame detected")

    clips = np.stack([_extract_clip(video, es - ES_OFFSET) for es in systole_frames])
    with torch.no_grad():
        preds = ef_model(torch.from_numpy(clips).to(device)).view(-1).cpu().numpy()
    return float(preds.mean())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", required=True, type=Path, help="Flat folder of 4CV DICOM files")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--weights", required=True, type=Path, help="deeplabv3_resnet50_random.pt")
    parser.add_argument("--ef-weights", required=True, type=Path, help="r2plus1d_18_32_2_pretrained.pt")
    parser.add_argument("--pattern", default="4cv", help="Substring filter on filenames (case-insensitive)")
    parser.add_argument("--device", default=None)
    args = parser.parse_args()

    device = torch.device(args.device) if args.device else torch.device(
        "cuda" if torch.cuda.is_available() else "mps" if torch.backends.mps.is_available() else "cpu"
    )
    print(f"Python {sys.version.split()[0]} | {platform.platform()} | OpenCV {cv2.__version__} | "
          f"NumPy {np.__version__} | PyTorch {torch.__version__} | torchvision {torchvision.__version__} | "
          f"pydicom {pydicom.__version__} | scikit-image {skimage.__version__} | SciPy {scipy.__version__} | "
          f"device {device}")

    dicom_files = sorted(
        f for f in args.input_dir.iterdir()
        if f.suffix.lower() == ".dcm" and args.pattern.lower() in f.name.lower()
    )
    if not dicom_files:
        print(f"No files matching '*{args.pattern}*.dcm' found in {args.input_dir}")
        return

    seg_model = load_segmentation_model(args.weights, device)
    ef_model = load_ef_model(args.ef_weights, device)

    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        converted = []
        for dicom_path in dicom_files:
            try:
                converted.append((dicom_path, convert_dicom_to_avi(dicom_path, Path(tmp))))
            except Exception:
                print(f"FAILED to convert: {dicom_path.name}")
                traceback.print_exc()
        if not converted:
            print("No videos converted successfully.")
            return

        mean, std = compute_mean_and_std([avi for _, avi in converted])

        for dicom_path, avi_path in converted:
            try:
                rows.append(dict(filename=dicom_path.name,
                                 reg_ef=reg_ef_for_video(avi_path, seg_model, ef_model, mean, std, device)))
            except Exception:
                print(f"FAILED: {dicom_path.name}")
                traceback.print_exc()

    print(f"Processed {len(rows)} of {len(dicom_files)} recordings; {len(dicom_files) - len(rows)} failed")
    if not rows:
        return

    args.output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.output_dir / "echonet_reg_ef.csv"
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["filename", "reg_ef"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {csv_path}")


if __name__ == "__main__":
    main()
