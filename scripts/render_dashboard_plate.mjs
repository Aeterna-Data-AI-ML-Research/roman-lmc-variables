import { writeFileSync } from 'node:fs';
import { fromImage } from 'ascii.rest/kit';
import { svg } from 'ascii.rest/svg';

const [input, output] = process.argv.slice(2);
const field = await fromImage(input, {
  name: 'Roman WFI09 F146 field',
  width: 98,
  style: 'shade',
  background: 'keep',
  color: false,
  invert: false,
  ramp: '  .,:;+=*#%@',
});
writeFileSync(output, svg(field, {
  dark: true,
  ink: '#a9d7ff',
  label: 'ASCII rendering of the Roman WFI09 star field',
}) + '\n');
