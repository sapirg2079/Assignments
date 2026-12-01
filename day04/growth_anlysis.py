import csv
from math import isfinite, log
from statistics import correlation, linear_regression

import matplotlib
matplotlib.use('Agg')  # מונע התנגשויות של ממשק גרפי בשרת
import matplotlib.pyplot as plt

def estimate_growth_phases(times, ods):
    """Return approximate phase labels and the measured time ranges they cover."""
    if any(not isfinite(time) for time in times) or any(
        right <= left for left, right in zip(times, times[1:])
    ):
        return []

    log_ods = [log(od) if isfinite(od) and od > 0 else None for od in ods]
    rates = [
        (right - left) / (times[i + 1] - times[i])
        if left is not None and right is not None else None
        for i, (left, right) in enumerate(zip(log_ods, log_ods[1:]))
    ]

    # Look for at least four points with a strong fit and consistent local slopes.
    slope_tolerance = 0.15
    best_rate = 0.0
    log_start = None
    for start in range(len(times) - 3):
        local_rates = rates[start:start + 3]
        if any(rate is None or rate <= 0 for rate in local_rates):
            continue

        window_times = times[start:start + 4]
        window_logs = log_ods[start:start + 4]
        slope = linear_regression(window_times, window_logs).slope
        if (
            slope > best_rate
            and all(abs(rate - slope) <= slope_tolerance * slope for rate in local_rates)
            and correlation(window_times, window_logs) ** 2 >= 0.995
        ):
            log_start = start
            best_rate = slope

    if log_start is None:
        return []

    log_end = log_start + 3
    while log_start > 0:
        rate = rates[log_start - 1]
        if rate is None or abs(rate - best_rate) > slope_tolerance * best_rate:
            break
        log_start -= 1
    while log_end < len(rates):
        rate = rates[log_end]
        if rate is None or abs(rate - best_rate) > slope_tolerance * best_rate:
            break
        log_end += 1

    phases = []
    lag_end = 0
    while lag_end < log_start:
        rate = rates[lag_end]
        if rate is None or not 0 <= rate <= 0.5 * best_rate:
            break
        lag_end += 1
    if lag_end:
        phases.append(('Possible lag', times[0], times[lag_end]))

    phases.append(('Exponential', times[log_start], times[log_end]))

    # Use the last occurrence of the peak so an exactly flat plateau is included.
    peak = max(range(len(ods)), key=lambda i: (ods[i], i))
    stationary_start = peak
    while stationary_start > log_end:
        rate = rates[stationary_start - 1]
        if rate is None or abs(rate) > 0.25 * best_rate or ods[stationary_start - 1] < 0.9 * ods[peak]:
            break
        stationary_start -= 1
    if stationary_start < peak:
        phases.append(('Possible stationary', times[stationary_start], times[peak]))

    decline_end = peak
    while decline_end < len(rates):
        rate = rates[decline_end]
        if rate is None or rate >= 0:
            break
        decline_end += 1
    if decline_end - peak >= 2:
        phases.append(('Post-peak decline', times[peak], times[decline_end]))

    return phases


def analyze_and_plot(csv_filepath, output_img_path):
    """ calcules the average growth rate and maximum yield from a CSV file containing time and OD600 measurements, and generates a growth curve plot saved as an image.
   
    """
    times = []
    ods = []

    with open(csv_filepath, mode='r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            times.append(float(row['time_hours']))
            ods.append(float(row['od600']))

    # calculating average growth rate and maximum yield
    total_time_diff = times[-1] - times[0]
    total_od_diff = ods[-1] - ods[0]
    avg_growth_rate = total_od_diff / total_time_diff
    max_yield = max(ods)

    # creating the plot and saving it as an image
    plt.figure(figsize=(6, 4))
    phase_colors = {
        'Possible lag': '#eab308',
        'Exponential': '#22c55e',
        'Possible stationary': '#a78bfa',
        'Post-peak decline': '#f87171',
    }
    for phase, start, end in estimate_growth_phases(times, ods):
        plt.axvspan(start, end, color=phase_colors[phase], alpha=0.24, label=f'{phase} ({start:g}-{end:g} h)')

    plt.plot(times, ods, marker='o', color='#2563eb', linewidth=2, label='OD600')
    plt.title('Bacterial Growth Curve', fontsize=12)
    plt.xlabel('Time (hours)', fontsize=10)
    plt.ylabel('OD600', fontsize=10)
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    
    # saving the image to the specified path
    plt.savefig(output_img_path)
    plt.close()

    return avg_growth_rate, max_yield
def smooth_single_dips(ods):
    """מתקנת נפילות רעש נקודתיות: אם מדידה נמוכה גם מהקודמת וגם מהבאה, היא מוחלפת בממוצע שלהן."""
    cleaned = list(ods)
    for i in range(1, len(cleaned) - 1):
        if cleaned[i] < cleaned[i - 1] and cleaned[i] < cleaned[i + 1]:
            cleaned[i] = (cleaned[i - 1] + cleaned[i + 1]) / 2
    return cleaned